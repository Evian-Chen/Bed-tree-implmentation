// PagedBedTree：磁碟版 Bed-tree / Bed+-tree。
//
// 與 BedTree.h (記憶體版) 使用同一組演算法與同一組 key/下界/signature，差別只在儲存：
//   * 樹的每個節點是一個固定大小的 page (預設 4096 bytes)，透過 BufferPool 讀寫
//   * 字串本身存在 leaf entry 裡 (key + id + [signature] + 字串)，查詢命中不必再去別處取字串
//   * 另有一個 heap 檔 (依 id 順序放所有字串)，給「不用索引的全掃描」對照組使用
// 兩個檔案各自一個 Pager、一個 BufferPool：樹檔 (索引) 與 heap 檔 (原始資料)。
//
// 頁面格式 (整數皆 little-endian)：
//   leaf    : [type=1][pad][count u16][pad u32] 之後是 count 個 entry：
//             key(kb bytes) id(u32) [sig>0 時: has_sig(u8) sig(S bytes)] len(u16) 字串bytes
//   internal: [type=2][pad][count u16][pad u32] 之後是 count 個 entry： child page(u32) lo key  hi key
//   heap    : [first_id u32][count u16][pad u16] 之後是 count 個： len(u16) 字串bytes
//
// 限制：索引檔不支援關閉後重新開啟 (每次執行重新 build)；單一 entry 必須放得進一頁。
// 失敗 (開檔失敗、磁碟滿、字串過長) 一律丟出 IoError，由 Engine.h 退回記憶體版。
#ifndef BED_PAGEDBEDTREE_H
#define BED_PAGEDBEDTREE_H

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <queue>
#include <string>
#include <vector>

#include "BedTree.h"
#include "BufferPool.h"

namespace bed {

struct PagedStorage {
    size_t tree_pages, heap_pages, leaves, internals, height, entries;
};

struct IoStats {
    uint64_t tree_reads = 0, heap_reads = 0, writes = 0, hits = 0, misses = 0;
    uint64_t reads() const { return tree_reads + heap_reads; }
};

class PagedBedTree {
public:
    PagedBedTree(const BedConfig& cfg, Pager* tree_pager, Pager* heap_pager, size_t tree_pool_pages,
                 size_t heap_pool_pages)
        : cfg_(fix(cfg)), z_(cfg_.L, cfg_.B), tp_(tree_pager), hp_(heap_pager),
          tpool_(tree_pager, tree_pool_pages), hpool_(heap_pager, heap_pool_pages),
          root_(0), height_(0), count_(0), n_leaves_(0), n_internals_(0), heap_used_(0) {
        if (cfg_.sig < 0 || cfg_.sig > kMaxSig) throw std::invalid_argument("sig must be 0..64");
        if (tree_pager->page_size() != heap_pager->page_size())
            throw std::invalid_argument("tree and heap pagers need the same page size");
        ps_ = tree_pager->page_size();
        kb_ = (z_.T + 7) / 8;
        icap_ = (ps_ - kHdr) / (4 + 2 * (size_t)kb_);
        if (icap_ < 3) throw IoError("page too small for internal nodes");
    }

    const BedConfig& config() const { return cfg_; }
    const ZOrder& zorder() const { return z_; }
    size_t size() const { return count_; }
    size_t total_ids() const { return alive_.size(); }
    bool alive(uint32_t id) const { return id < alive_.size() && alive_[id]; }

    // ---- I/O 統計 -------------------------------------------------------
    IoStats io() const {
        IoStats s;
        s.tree_reads = tp_->reads();
        s.heap_reads = hp_->reads();
        s.writes = tp_->writes() + hp_->writes();
        s.hits = tpool_.hits() + hpool_.hits();
        s.misses = tpool_.misses() + hpool_.misses();
        return s;
    }
    void reset_io() { tpool_.reset_counters(); hpool_.reset_counters(); }
    // 寫回並清空快取：之後的第一次查詢就是 cold cache (每個 page 都要真的讀)
    void drop_cache() { tpool_.drop_all(); hpool_.drop_all(); }
    void flush() { tpool_.flush_all(); hpool_.flush_all(); }

    PagedStorage storage() const {
        PagedStorage s;
        s.tree_pages = tp_->num_pages();
        s.heap_pages = hp_->num_pages();
        s.leaves = n_leaves_;
        s.internals = n_internals_;
        s.height = (size_t)height_;
        s.entries = count_;
        return s;
    }

    // ---- 建樹 -----------------------------------------------------------
    void build(const std::vector<std::string>& data) {
        if (height_ != 0 || !alive_.empty()) throw std::logic_error("PagedBedTree::build: already built");
        std::vector<Entry> es;
        es.reserve(data.size());
        for (size_t i = 0; i < data.size(); ++i) {
            heap_append(data[i]);
            alive_.push_back(1);
            es.push_back(make_entry((uint32_t)i, data[i]));
        }
        std::sort(es.begin(), es.end(), [](const Entry& a, const Entry& b) {
            if (a.key != b.key) return a.key < b.key;
            return a.id < b.id;
        });
        count_ = es.size();

        struct Kid2 { uint32_t page; ZKey lo, hi; };
        std::vector<Kid2> level;
        const size_t budget = kHdr + (size_t)((double)(ps_ - kHdr) * cfg_.fill);
        size_t i = 0;
        if (es.empty()) {  // 空樹：一個空 leaf
            uint32_t pid;
            uint8_t* b = tpool_.new_page(&pid);
            b[0] = 1;
            tpool_.unpin(pid, true);
            Kid2 k; k.page = pid;
            level.push_back(k);
            ++n_leaves_;
        }
        while (i < es.size()) {
            uint32_t pid;
            uint8_t* b = tpool_.new_page(&pid);
            uint8_t* p = b + kHdr;
            size_t used = kHdr, first = i;
            while (i < es.size()) {
                const std::string& s = data[es[i].id];
                size_t eb = leaf_ent_bytes(s.size());
                if (eb > ps_ - kHdr) { tpool_.unpin(pid, true); throw IoError("one entry does not fit in a page; use a larger page size"); }
                if (used + eb > budget && i > first) break;
                put_ent(p, es[i], s.data(), (int)s.size());
                used += eb;
                ++i;
            }
            b[0] = 1;
            wr16(b + 2, (uint16_t)(i - first));
            tpool_.unpin(pid, true);
            Kid2 k;
            k.page = pid; k.lo = es[first].key; k.hi = es[i - 1].key;
            level.push_back(k);
            ++n_leaves_;
        }
        height_ = 1;
        const size_t gcap = std::max<size_t>(2, (size_t)((double)icap_ * cfg_.fill));
        while (level.size() > 1) {
            std::vector<Kid2> next;
            size_t a = 0;
            while (a < level.size()) {
                size_t e = std::min(level.size(), a + gcap);
                if (level.size() - e == 1) e = level.size();  // 避免最後只剩一個孩子的節點
                if (e - a > icap_) e = a + icap_;
                uint32_t pid;
                uint8_t* b = tpool_.new_page(&pid);
                b[0] = 2;
                wr16(b + 2, (uint16_t)(e - a));
                uint8_t* p = b + kHdr;
                for (size_t k = a; k < e; ++k) {
                    wr32(p, level[k].page); p += 4;
                    level[k].lo.to_bytes(p, kb_); p += kb_;
                    level[k].hi.to_bytes(p, kb_); p += kb_;
                }
                tpool_.unpin(pid, true);
                Kid2 nk;
                nk.page = pid; nk.lo = level[a].lo; nk.hi = level[e - 1].hi;
                next.push_back(nk);
                ++n_internals_;
                a = e;
            }
            level.swap(next);
            ++height_;
        }
        root_ = level[0].page;
        flush();
    }

    // ---- 更新 -----------------------------------------------------------
    uint32_t insert(const std::string& s) {
        if (height_ == 0) build(std::vector<std::string>());
        uint32_t id = (uint32_t)alive_.size();
        heap_append(s);
        alive_.push_back(1);
        Entry e = make_entry(id, s);
        Res r;
        insert_rec(root_, height_, e, s, r);
        if (r.split) {
            uint32_t pid;
            uint8_t* b = tpool_.new_page(&pid);
            b[0] = 2;
            wr16(b + 2, 2);
            uint8_t* p = b + kHdr;
            wr32(p, root_); p += 4;
            r.lo.to_bytes(p, kb_); p += kb_;
            r.hi.to_bytes(p, kb_); p += kb_;
            wr32(p, r.page2); p += 4;
            r.lo2.to_bytes(p, kb_); p += kb_;
            r.hi2.to_bytes(p, kb_);
            tpool_.unpin(pid, true);
            root_ = pid;
            ++height_;
            ++n_internals_;
        }
        ++count_;
        return id;
    }

    bool erase(uint32_t id) {
        if (!alive(id)) return false;
        std::string s = heap_get(id);
        Entry e = make_entry(id, s);
        if (!erase_rec(root_, height_, e.key, id)) return false;
        alive_[id] = 0;
        --count_;
        return true;
    }

    // ---- 查詢 -----------------------------------------------------------
    std::vector<uint32_t> range_query(const std::string& q, int tau, QueryStats* st = nullptr) {
        QueryStats local;
        QueryStats& S = st ? *st : local;
        Ctx c = make_ctx(q, tau);
        std::vector<uint32_t> out;
        if (height_ > 0) search(root_, height_, c, out, S);
        std::sort(out.begin(), out.end());
        S.results += out.size();
        return out;
    }

    std::vector<uint32_t> scan_query(const std::string& q, int tau, QueryStats* st = nullptr) {
        QueryStats local;
        QueryStats& S = st ? *st : local;
        std::vector<uint32_t> out;
        std::vector<HE> v;
        for (uint32_t pg = 0; pg < hp_->num_pages(); ++pg) {
            const uint8_t* b = hpool_.pin(pg);
            uint32_t first = parse_heap(b, v);
            for (size_t i = 0; i < v.size(); ++i) {
                uint32_t id = first + (uint32_t)i;
                if (!alive_[id]) continue;
                ++S.entries_scanned;
                if (std::abs(v[i].len - (int)q.size()) > tau) { ++S.len_skipped; continue; }
                ++S.dp_calls;
                if (verify_ed_raw(q.data(), (int)q.size(), v[i].s, v[i].len, tau) <= tau) out.push_back(id);
            }
            hpool_.unpin(pg, false);
        }
        S.results += out.size();
        return out;
    }

    std::vector<DistId> topk_query(const std::string& q, size_t k, QueryStats* st = nullptr,
                                   bool best_first = false) {
        QueryStats local;
        QueryStats& S = st ? *st : local;
        std::vector<DistId> out;
        if (k == 0 || count_ == 0) return out;
        Ctx c = make_ctx(q, 0);
        TopK tk;
        tk.k = k;
        topk_search(root_, height_, c, tk, S, best_first);
        while (!tk.h.empty()) { out.push_back(tk.h.top()); tk.h.pop(); }
        std::sort(out.begin(), out.end());
        S.results += out.size();
        return out;
    }

    std::vector<DistId> scan_topk(const std::string& q, size_t k, QueryStats* st = nullptr) {
        QueryStats local;
        QueryStats& S = st ? *st : local;
        std::vector<DistId> out;
        if (k == 0) return out;
        TopK tk;
        tk.k = k;
        std::vector<HE> v;
        for (uint32_t pg = 0; pg < hp_->num_pages(); ++pg) {
            const uint8_t* b = hpool_.pin(pg);
            uint32_t first = parse_heap(b, v);
            for (size_t i = 0; i < v.size(); ++i) {
                uint32_t id = first + (uint32_t)i;
                if (!alive_[id]) continue;
                ++S.entries_scanned;
                int lim = tk.limit();
                if (lim < 0) break;
                if (std::abs(v[i].len - (int)q.size()) > lim) { ++S.len_skipped; continue; }
                int cap = std::max((int)q.size(), v[i].len);
                int t = std::min(lim, cap);
                ++S.dp_calls;
                int d = verify_ed_raw(q.data(), (int)q.size(), v[i].s, v[i].len, t);
                if (d <= t) tk.offer(d, id);
            }
            hpool_.unpin(pg, false);
        }
        while (!tk.h.empty()) { out.push_back(tk.h.top()); tk.h.pop(); }
        std::sort(out.begin(), out.end());
        S.results += out.size();
        return out;
    }

    std::vector<IdPair> join(PagedBedTree& other, int tau, QueryStats* st = nullptr) {
        if (other.cfg_.n != cfg_.n || other.cfg_.L != cfg_.L || other.cfg_.B != cfg_.B ||
            other.cfg_.sig != cfg_.sig)
            throw std::invalid_argument("join: both trees need the same n/L/B/sig");
        QueryStats local;
        QueryStats& S = st ? *st : local;
        std::vector<IdPair> out;
        if (count_ == 0 || other.count_ == 0) return out;
        join_rec(root_, height_, other, other.root_, other.height_, tau, &other == this, out, S);
        std::sort(out.begin(), out.end());
        S.results += out.size();
        return out;
    }

    // 對照組：以 heap 頁為單位的 block nested loop
    std::vector<IdPair> scan_join(PagedBedTree& other, int tau, QueryStats* st = nullptr) {
        QueryStats local;
        QueryStats& S = st ? *st : local;
        const bool self = (&other == this);
        std::vector<IdPair> out;
        std::vector<HE> va, vb;
        for (uint32_t pa = 0; pa < hp_->num_pages(); ++pa) {
            const uint8_t* ba = hpool_.pin(pa);
            uint32_t fa = parse_heap(ba, va);
            for (uint32_t pb = self ? pa : 0; pb < other.hp_->num_pages(); ++pb) {
                const uint8_t* bb = other.hpool_.pin(pb);
                uint32_t fb = parse_heap(bb, vb);
                for (size_t i = 0; i < va.size(); ++i) {
                    uint32_t ia = fa + (uint32_t)i;
                    if (!alive_[ia]) continue;
                    for (size_t j = (self && pa == pb) ? i + 1 : 0; j < vb.size(); ++j) {
                        uint32_t ib = fb + (uint32_t)j;
                        if (!other.alive_[ib]) continue;
                        ++S.entries_scanned;
                        if (std::abs(va[i].len - vb[j].len) > tau) { ++S.len_skipped; continue; }
                        ++S.dp_calls;
                        if (verify_ed_raw(va[i].s, va[i].len, vb[j].s, vb[j].len, tau) <= tau)
                            out.push_back(IdPair(ia, ib));
                    }
                }
                other.hpool_.unpin(pb, false);
            }
            hpool_.unpin(pa, false);
        }
        std::sort(out.begin(), out.end());
        S.results += out.size();
        return out;
    }

    // 取回字串 (由 heap 檔)
    std::string str(uint32_t id) { return heap_get(id); }

    // 檢查結構：key 排序、每個 leaf entry 落在父節點記錄的 [lo,hi] 內、entry 數與 count 一致
    bool check_invariants(std::string* why = nullptr) {
        size_t total = 0;
        ZKey prev;
        bool have_prev = false;
        bool ok = check_rec(root_, height_, nullptr, nullptr, total, prev, have_prev, why);
        if (ok && total != count_) {
            ok = false;
            if (why) *why = "entry count mismatch";
        }
        return ok;
    }

private:
    static const size_t kHdr = 8;

    struct Ctx {
        const std::string* q;
        int tau;
        std::vector<uint32_t> vq, sq, lb, ub, pt;
    };
    struct TopK {
        size_t k = 0;
        std::priority_queue<DistId> h;
        int limit() const { return h.size() < k ? INT_MAX / 2 : h.top().first - 1; }
        void offer(int d, uint32_t id) { h.push(DistId(d, id)); if (h.size() > k) h.pop(); }
    };
    struct Kid { uint32_t page; ZKey lo, hi; };
    struct LE { Entry e; std::string s; };
    struct HE { const char* s; int len; };
    struct EV {  // leaf entry 的唯讀視圖 (指向 page 緩衝區內部)
        const uint8_t* kb;
        uint32_t id;
        uint8_t has_sig;
        const uint8_t* sig;
        const char* s;
        int len;
    };
    struct Res {
        bool split = false;
        uint32_t page2 = 0;
        ZKey lo, hi, lo2, hi2;
    };

    static BedConfig fix(BedConfig c) {
        if (c.B == 0) c.B = ZOrder::default_bits(c.L);
        return c;
    }

    // ---- 位元組工具 ------------------------------------------------------
    static void wr16(uint8_t* p, uint16_t v) { p[0] = (uint8_t)v; p[1] = (uint8_t)(v >> 8); }
    static void wr32(uint8_t* p, uint32_t v) { for (int i = 0; i < 4; ++i) p[i] = (uint8_t)(v >> (8 * i)); }
    static uint16_t rd16(const uint8_t* p) { return (uint16_t)(p[0] | (p[1] << 8)); }
    static uint32_t rd32(const uint8_t* p) {
        return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
    }

    size_t leaf_ent_bytes(size_t len) const {
        return (size_t)kb_ + 4 + (cfg_.sig > 0 ? 1 + (size_t)cfg_.sig : 0) + 2 + len;
    }

    void put_ent(uint8_t*& p, const Entry& e, const char* s, int len) const {
        e.key.to_bytes(p, kb_); p += kb_;
        wr32(p, e.id); p += 4;
        if (cfg_.sig > 0) {
            *p++ = e.has_sig;
            std::memcpy(p, e.sig, (size_t)cfg_.sig);
            p += cfg_.sig;
        }
        wr16(p, (uint16_t)len); p += 2;
        std::memcpy(p, s, (size_t)len); p += len;
    }

    // 解析 leaf 內的下一個 entry
    void next_ent(const uint8_t*& p, EV& v) const {
        v.kb = p; p += kb_;
        v.id = rd32(p); p += 4;
        if (cfg_.sig > 0) {
            v.has_sig = *p++;
            v.sig = p;
            p += cfg_.sig;
        } else {
            v.has_sig = 0;
            v.sig = nullptr;
        }
        v.len = rd16(p); p += 2;
        v.s = reinterpret_cast<const char*>(p);
        p += v.len;
    }

    Entry make_entry(uint32_t id, const std::string& s) const {
        Entry e;
        e.id = id;
        std::vector<uint32_t> v, sg;
        StringMapper::two_resolution(s, cfg_.n, cfg_.L, cfg_.sig, v, sg);
        e.key = z_.encode(v);
        if (cfg_.sig > 0) {
            e.has_sig = 1;
            for (int d = 0; d < cfg_.sig; ++d) {
                if (sg[d] > 255) { e.has_sig = 0; break; }
                e.sig[d] = (uint8_t)sg[d];
            }
        }
        return e;
    }

    Ctx make_ctx(const std::string& q, int tau) const {
        Ctx c;
        c.q = &q;
        c.tau = tau;
        StringMapper::two_resolution(q, cfg_.n, cfg_.L, cfg_.sig, c.vq, c.sq);
        c.lb.resize(cfg_.L);
        c.ub.resize(cfg_.L);
        c.pt.resize(cfg_.L);
        return c;
    }

    // ---- heap 檔 ---------------------------------------------------------
    void heap_append(const std::string& s) {
        if (s.size() + 2 > ps_ - kHdr) throw IoError("string longer than a page; use a larger page size");
        uint32_t id = (uint32_t)alive_.size();
        if (hp_->num_pages() == 0 || heap_used_ + 2 + s.size() > ps_) {
            uint32_t pid;
            uint8_t* b = hpool_.new_page(&pid);
            wr32(b, id);
            hpool_.unpin(pid, true);
            heap_first_.push_back(id);
            heap_used_ = kHdr;
        }
        uint32_t pid = hp_->num_pages() - 1;
        uint8_t* b = hpool_.pin(pid);
        uint16_t cnt = rd16(b + 4);
        uint8_t* p = b + heap_used_;
        wr16(p, (uint16_t)s.size());
        std::memcpy(p + 2, s.data(), s.size());
        heap_used_ += 2 + s.size();
        wr16(b + 4, (uint16_t)(cnt + 1));
        hpool_.unpin(pid, true);
    }

    uint32_t parse_heap(const uint8_t* b, std::vector<HE>& v) const {
        v.clear();
        uint16_t cnt = rd16(b + 4);
        const uint8_t* p = b + kHdr;
        for (uint16_t i = 0; i < cnt; ++i) {
            HE h;
            h.len = rd16(p);
            h.s = reinterpret_cast<const char*>(p + 2);
            v.push_back(h);
            p += 2 + h.len;
        }
        return rd32(b);
    }

    std::string heap_get(uint32_t id) {
        size_t pg = (size_t)(std::upper_bound(heap_first_.begin(), heap_first_.end(), id) - heap_first_.begin()) - 1;
        const uint8_t* b = hpool_.pin((uint32_t)pg);
        std::vector<HE> v;
        uint32_t first = parse_heap(b, v);
        std::string s(v[id - first].s, (size_t)v[id - first].len);
        hpool_.unpin((uint32_t)pg, false);
        return s;
    }

    // ---- 節點讀取 (複製出來後立刻 unpin) -------------------------------------
    void load_internal(uint32_t pid, std::vector<Kid>& kids) {
        const uint8_t* b = tpool_.pin(pid);
        uint16_t cnt = rd16(b + 2);
        kids.resize(cnt);
        const uint8_t* p = b + kHdr;
        for (uint16_t i = 0; i < cnt; ++i) {
            kids[i].page = rd32(p); p += 4;
            kids[i].lo = ZKey::from_bytes(p, kb_); p += kb_;
            kids[i].hi = ZKey::from_bytes(p, kb_); p += kb_;
        }
        tpool_.unpin(pid, false);
    }

    void store_internal(uint32_t pid, const std::vector<Kid>& kids, size_t from, size_t to) {
        uint8_t* b = tpool_.pin(pid);
        std::memset(b, 0, ps_);
        b[0] = 2;
        wr16(b + 2, (uint16_t)(to - from));
        uint8_t* p = b + kHdr;
        for (size_t i = from; i < to; ++i) {
            wr32(p, kids[i].page); p += 4;
            kids[i].lo.to_bytes(p, kb_); p += kb_;
            kids[i].hi.to_bytes(p, kb_); p += kb_;
        }
        tpool_.unpin(pid, true);
    }

    void load_leaf(uint32_t pid, std::vector<LE>& es) {
        const uint8_t* b = tpool_.pin(pid);
        uint16_t cnt = rd16(b + 2);
        es.resize(cnt);
        const uint8_t* p = b + kHdr;
        for (uint16_t i = 0; i < cnt; ++i) {
            EV v;
            next_ent(p, v);
            Entry& e = es[i].e;
            e = Entry();
            e.key = ZKey::from_bytes(v.kb, kb_);
            e.id = v.id;
            e.has_sig = v.has_sig;
            if (v.sig) std::memcpy(e.sig, v.sig, (size_t)cfg_.sig);
            es[i].s.assign(v.s, (size_t)v.len);
        }
        tpool_.unpin(pid, false);
    }

    void store_leaf(uint32_t pid, const std::vector<LE>& es, size_t from, size_t to) {
        uint8_t* b = tpool_.pin(pid);
        std::memset(b, 0, ps_);
        b[0] = 1;
        wr16(b + 2, (uint16_t)(to - from));
        uint8_t* p = b + kHdr;
        for (size_t i = from; i < to; ++i) put_ent(p, es[i].e, es[i].s.data(), (int)es[i].s.size());
        tpool_.unpin(pid, true);
    }

    // ---- 更新 ------------------------------------------------------------
    static bool kid_less(const Entry& a, const Entry& b) {
        if (a.key != b.key) return a.key < b.key;
        return a.id < b.id;
    }

    void insert_rec(uint32_t pid, int lvl, const Entry& e, const std::string& s, Res& r) {
        if (lvl == 1) {
            std::vector<LE> es;
            load_leaf(pid, es);
            LE ne;
            ne.e = e;
            ne.s = s;
            size_t pos = 0;
            while (pos < es.size() && !kid_less(e, es[pos].e)) ++pos;
            es.insert(es.begin() + pos, ne);
            size_t total = kHdr;
            for (size_t i = 0; i < es.size(); ++i) total += leaf_ent_bytes(es[i].s.size());
            if (leaf_ent_bytes(s.size()) > ps_ - kHdr) throw IoError("one entry does not fit in a page");
            if (total <= ps_) {
                store_leaf(pid, es, 0, es.size());
                r.split = false;
                r.lo = es.front().e.key;
                r.hi = es.back().e.key;
                return;
            }
            // 依位元組數對半切
            size_t acc = kHdr, cut = 1;
            for (size_t i = 0; i < es.size(); ++i) {
                acc += leaf_ent_bytes(es[i].s.size());
                if (acc * 2 >= total) { cut = i + 1; break; }
            }
            if (cut >= es.size()) cut = es.size() - 1;
            if (cut < 1) cut = 1;
            uint32_t np;
            uint8_t* nb = tpool_.new_page(&np);
            (void)nb;
            tpool_.unpin(np, true);
            store_leaf(pid, es, 0, cut);
            store_leaf(np, es, cut, es.size());
            ++n_leaves_;
            r.split = true;
            r.page2 = np;
            r.lo = es.front().e.key;
            r.hi = es[cut - 1].e.key;
            r.lo2 = es[cut].e.key;
            r.hi2 = es.back().e.key;
            return;
        }
        std::vector<Kid> kids;
        load_internal(pid, kids);
        size_t idx = 0;
        for (size_t i = 0; i < kids.size(); ++i)
            if (!(e.key < kids[i].lo)) idx = i;
        Res cr;
        insert_rec(kids[idx].page, lvl - 1, e, s, cr);
        kids[idx].lo = cr.lo;
        kids[idx].hi = cr.hi;
        if (cr.split) {
            Kid nk;
            nk.page = cr.page2; nk.lo = cr.lo2; nk.hi = cr.hi2;
            kids.insert(kids.begin() + idx + 1, nk);
        }
        if (kids.size() <= icap_) {
            store_internal(pid, kids, 0, kids.size());
            r.split = false;
            r.lo = kids.front().lo;
            r.hi = kids.back().hi;
            return;
        }
        size_t cut = kids.size() / 2;
        uint32_t np;
        tpool_.new_page(&np);
        tpool_.unpin(np, true);
        store_internal(pid, kids, 0, cut);
        store_internal(np, kids, cut, kids.size());
        ++n_internals_;
        r.split = true;
        r.page2 = np;
        r.lo = kids.front().lo;
        r.hi = kids[cut - 1].hi;
        r.lo2 = kids[cut].lo;
        r.hi2 = kids.back().hi;
    }

    bool erase_rec(uint32_t pid, int lvl, const ZKey& key, uint32_t id) {
        if (lvl == 1) {
            std::vector<LE> es;
            load_leaf(pid, es);
            for (size_t i = 0; i < es.size(); ++i)
                if (es[i].e.id == id) {
                    es.erase(es.begin() + i);
                    store_leaf(pid, es, 0, es.size());
                    return true;
                }
            return false;
        }
        std::vector<Kid> kids;
        load_internal(pid, kids);
        for (size_t i = 0; i < kids.size(); ++i) {
            if (key < kids[i].lo || kids[i].hi < key) continue;
            if (erase_rec(kids[i].page, lvl - 1, key, id)) return true;
        }
        return false;
    }

    // ---- 範圍查詢 --------------------------------------------------------
    void search(uint32_t pid, int lvl, Ctx& c, std::vector<uint32_t>& out, QueryStats& S) {
        const std::string& q = *c.q;
        if (lvl == 1) {
            ++S.leaf_visited;
            const uint8_t* b = tpool_.pin(pid);
            uint16_t cnt = rd16(b + 2);
            const uint8_t* p = b + kHdr;
            for (uint16_t i = 0; i < cnt; ++i) {
                EV e;
                next_ent(p, e);
                ++S.entries_scanned;
                z_.decode_bytes(e.kb, c.pt.data());
                if (z_.lower_bound_ed(c.vq.data(), c.pt.data(), c.pt.data(), cfg_.n) > c.tau) { ++S.pruned_by_key; continue; }
                if (cfg_.sig > 0 && e.has_sig && sig_lower_bound(c.sq.data(), e.sig, cfg_.sig, cfg_.n) > c.tau) {
                    ++S.pruned_by_sig;
                    continue;
                }
                if (std::abs(e.len - (int)q.size()) > c.tau) { ++S.len_skipped; continue; }
                ++S.dp_calls;
                if (verify_ed_raw(q.data(), (int)q.size(), e.s, e.len, c.tau) <= c.tau) out.push_back(e.id);
            }
            tpool_.unpin(pid, false);
            return;
        }
        ++S.internal_visited;
        std::vector<Kid> kids;
        load_internal(pid, kids);
        for (size_t i = 0; i < kids.size(); ++i) {
            z_.bounds(kids[i].lo, kids[i].hi, c.lb.data(), c.ub.data());
            if (z_.lower_bound_ed(c.vq.data(), c.lb.data(), c.ub.data(), cfg_.n) > c.tau) {
                ++S.children_pruned;
                continue;
            }
            search(kids[i].page, lvl - 1, c, out, S);
        }
    }

    // ---- top-k -----------------------------------------------------------
    void topk_search(uint32_t pid, int lvl, Ctx& c, TopK& tk, QueryStats& S, bool best_first) {
        const std::string& q = *c.q;
        if (lvl == 1) {
            ++S.leaf_visited;
            const uint8_t* b = tpool_.pin(pid);
            uint16_t cnt = rd16(b + 2);
            const uint8_t* p = b + kHdr;
            for (uint16_t i = 0; i < cnt; ++i) {
                EV e;
                next_ent(p, e);
                ++S.entries_scanned;
                int lim = tk.limit();
                if (lim < 0) break;
                z_.decode_bytes(e.kb, c.pt.data());
                if (z_.lower_bound_ed(c.vq.data(), c.pt.data(), c.pt.data(), cfg_.n) > lim) { ++S.pruned_by_key; continue; }
                if (cfg_.sig > 0 && e.has_sig && sig_lower_bound(c.sq.data(), e.sig, cfg_.sig, cfg_.n) > lim) {
                    ++S.pruned_by_sig;
                    continue;
                }
                if (std::abs(e.len - (int)q.size()) > lim) { ++S.len_skipped; continue; }
                int cap = std::max((int)q.size(), e.len);
                int t = std::min(lim, cap);
                ++S.dp_calls;
                int d = verify_ed_raw(q.data(), (int)q.size(), e.s, e.len, t);
                if (d <= t) tk.offer(d, e.id);
            }
            tpool_.unpin(pid, false);
            return;
        }
        ++S.internal_visited;
        std::vector<Kid> kids;
        load_internal(pid, kids);
        const size_t m = kids.size();
        std::vector<int> lbv(m);
        std::vector<size_t> ord(m);
        for (size_t i = 0; i < m; ++i) {
            z_.bounds(kids[i].lo, kids[i].hi, c.lb.data(), c.ub.data());
            lbv[i] = z_.lower_bound_ed(c.vq.data(), c.lb.data(), c.ub.data(), cfg_.n);
            ord[i] = i;
        }
        if (best_first)
            std::stable_sort(ord.begin(), ord.end(), [&](size_t a, size_t b2) { return lbv[a] < lbv[b2]; });
        for (size_t oi = 0; oi < m; ++oi) {
            size_t i = ord[oi];
            if (lbv[i] > tk.limit()) { ++S.children_pruned; continue; }
            topk_search(kids[i].page, lvl - 1, c, tk, S, best_first);
        }
    }

    // ---- join ------------------------------------------------------------
    // leaf 的 key 範圍 (空 leaf = 無限制，不剪)
    void leaf_bounds(PagedBedTree& t, uint32_t pid, uint32_t* lb, uint32_t* ub) {
        const int L = cfg_.L;
        const uint8_t* b = t.tpool_.pin(pid);
        uint16_t cnt = rd16(b + 2);
        if (cnt == 0) {
            for (int d = 0; d < L; ++d) { lb[d] = 0; ub[d] = z_.maxv; }
            t.tpool_.unpin(pid, false);
            return;
        }
        const uint8_t* p = b + kHdr;
        EV first, last;
        next_ent(p, first);
        last = first;
        for (uint16_t i = 1; i < cnt; ++i) next_ent(p, last);
        ZKey lo = ZKey::from_bytes(first.kb, kb_), hi = ZKey::from_bytes(last.kb, kb_);
        z_.bounds(lo, hi, lb, ub);
        t.tpool_.unpin(pid, false);
    }

    void join_rec(uint32_t a, int la, PagedBedTree& other, uint32_t b, int lb_, int tau, bool self,
                  std::vector<IdPair>& out, QueryStats& S) {
        if (la == 1 && lb_ == 1) { join_leaves(a, other, b, tau, self, out, S); return; }
        ++S.internal_visited;
        const int L = cfg_.L;
        std::vector<uint32_t> A_l, A_u, B_l, B_u;
        std::vector<Kid> ka, kb2;
        size_t na = 1, nb = 1;
        if (la > 1) {
            load_internal(a, ka);
            na = ka.size();
            A_l.resize(na * L); A_u.resize(na * L);
            for (size_t i = 0; i < na; ++i) z_.bounds(ka[i].lo, ka[i].hi, &A_l[i * L], &A_u[i * L]);
        } else {
            A_l.resize(L); A_u.resize(L);
            leaf_bounds(*this, a, &A_l[0], &A_u[0]);
        }
        if (lb_ > 1) {
            other.load_internal(b, kb2);
            nb = kb2.size();
            B_l.resize(nb * L); B_u.resize(nb * L);
            for (size_t j = 0; j < nb; ++j) z_.bounds(kb2[j].lo, kb2[j].hi, &B_l[j * L], &B_u[j * L]);
        } else {
            B_l.resize(L); B_u.resize(L);
            leaf_bounds(other, b, &B_l[0], &B_u[0]);
        }
        const bool same = self && a == b && la == lb_;
        for (size_t i = 0; i < na; ++i)
            for (size_t j = same ? i : 0; j < nb; ++j) {
                if (z_.pair_lower_bound_ed(&A_l[i * L], &A_u[i * L], &B_l[j * L], &B_u[j * L], cfg_.n) > tau) {
                    ++S.children_pruned;
                    continue;
                }
                join_rec(la > 1 ? ka[i].page : a, la > 1 ? la - 1 : la, other, lb_ > 1 ? kb2[j].page : b,
                         lb_ > 1 ? lb_ - 1 : lb_, tau, self, out, S);
            }
    }

    void join_leaves(uint32_t a, PagedBedTree& other, uint32_t b, int tau, bool self, std::vector<IdPair>& out,
                     QueryStats& S) {
        ++S.leaf_visited;
        const int L = cfg_.L;
        const bool same = self && a == b;
        const uint8_t* ba = tpool_.pin(a);
        const uint8_t* bb = same ? ba : other.tpool_.pin(b);
        std::vector<EV> ea, eb;
        parse_leaf(ba, ea);
        if (!same) parse_leaf(bb, eb);
        const std::vector<EV>& ebr = same ? ea : eb;
        const size_t na = ea.size(), nb = ebr.size();
        std::vector<uint32_t> va(na * L), vb;
        for (size_t i = 0; i < na; ++i) z_.decode_bytes(ea[i].kb, &va[i * L]);
        if (!same) {
            vb.resize(nb * L);
            for (size_t j = 0; j < nb; ++j) z_.decode_bytes(eb[j].kb, &vb[j * L]);
        }
        const std::vector<uint32_t>& vbr = same ? va : vb;
        for (size_t i = 0; i < na; ++i)
            for (size_t j = same ? i + 1 : 0; j < nb; ++j) {
                ++S.entries_scanned;
                if (z_.pair_lower_bound_ed(&va[i * L], &va[i * L], &vbr[j * L], &vbr[j * L], cfg_.n) > tau) {
                    ++S.pruned_by_key;
                    continue;
                }
                if (cfg_.sig > 0 && ea[i].has_sig && ebr[j].has_sig &&
                    sig_pair_lower_bound(ea[i].sig, ebr[j].sig, cfg_.sig, cfg_.n) > tau) {
                    ++S.pruned_by_sig;
                    continue;
                }
                if (std::abs(ea[i].len - ebr[j].len) > tau) { ++S.len_skipped; continue; }
                ++S.dp_calls;
                if (verify_ed_raw(ea[i].s, ea[i].len, ebr[j].s, ebr[j].len, tau) <= tau) {
                    if (self) out.push_back(IdPair(std::min(ea[i].id, ebr[j].id), std::max(ea[i].id, ebr[j].id)));
                    else out.push_back(IdPair(ea[i].id, ebr[j].id));
                }
            }
        if (!same) other.tpool_.unpin(b, false);
        tpool_.unpin(a, false);
    }

    void parse_leaf(const uint8_t* b, std::vector<EV>& v) const {
        uint16_t cnt = rd16(b + 2);
        v.resize(cnt);
        const uint8_t* p = b + kHdr;
        for (uint16_t i = 0; i < cnt; ++i) next_ent(p, v[i]);
    }

    // ---- 結構檢查 --------------------------------------------------------
    bool check_rec(uint32_t pid, int lvl, const ZKey* lo, const ZKey* hi, size_t& total, ZKey& prev, bool& have_prev,
                   std::string* why) {
        if (lvl == 1) {
            std::vector<LE> es;
            load_leaf(pid, es);
            for (size_t i = 0; i < es.size(); ++i) {
                const ZKey& k = es[i].e.key;
                if (have_prev && k < prev) { if (why) *why = "keys not sorted"; return false; }
                if ((lo && k < *lo) || (hi && *hi < k)) { if (why) *why = "entry outside parent bounds"; return false; }
                prev = k;
                have_prev = true;
            }
            total += es.size();
            return true;
        }
        std::vector<Kid> kids;
        load_internal(pid, kids);
        for (size_t i = 0; i < kids.size(); ++i) {
            if (!check_rec(kids[i].page, lvl - 1, &kids[i].lo, &kids[i].hi, total, prev, have_prev, why)) return false;
        }
        return true;
    }

    BedConfig cfg_;
    ZOrder z_;
    Pager* tp_;
    Pager* hp_;
    BufferPool tpool_, hpool_;
    uint32_t ps_ = 0;
    int kb_ = 0;
    size_t icap_ = 0;
    uint32_t root_;
    int height_;
    size_t count_, n_leaves_, n_internals_;
    size_t heap_used_;
    std::vector<uint32_t> heap_first_;
    std::vector<char> alive_;
};

}  // namespace bed

#endif
