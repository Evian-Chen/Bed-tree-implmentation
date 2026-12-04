// Bed-tree (gram counting order) 與 Bed+-tree (two-resolution gram signatures)
//
//   cfg.sig == 0  : 原版 Bed-tree。key = L 維 gram 計數向量的 z-order。
//   cfg.sig  > 0  : Bed+-tree。排序仍用 L 維 (低維)，但每個 leaf entry 額外存 sig 維
//                   (高維) 的計數 signature，進 DP 之前先用它算 Eq.(4) 下界過濾。
// 兩者共用同一份程式，差別只在是否存/使用 signature，比較才公平。
#ifndef BED_BEDTREE_H
#define BED_BEDTREE_H

#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstring>
#include <queue>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "BPlusTree.h"
#include "EditDistance.h"
#include "StringMapper.h"
#include "ZOrder.h"

namespace bed {

const int kMaxSig = 64;

struct BedConfig {
    int n = 2;                  // gram 長度
    int L = 4;                  // 排序用的 bucket 數 (低維)
    int B = 0;                  // z-order 每維 bit 數；0 = 自動
    int sig = 0;                // signature bucket 數；0 = 不使用 (原版 Bed-tree)
    size_t page_bytes = 4096;   // 模擬的 page 大小，用來決定節點容量
    size_t string_bytes = 24;   // 估計 leaf 內每個字串佔的 bytes (只影響節點容量)
    double fill = 0.9;          // bulk load 填充率
};

struct Entry {
    ZKey key;
    uint32_t id;
    uint8_t has_sig;            // 0 表示該字串 gram 數 > 255，signature 飽和不可用
    uint8_t sig[kMaxSig];
    Entry() : id(0), has_sig(0) { std::memset(sig, 0, sizeof(sig)); }
};

struct QueryStats {
    uint64_t internal_visited = 0;  // 讀到的內部節點數 (≈ page reads)
    uint64_t leaf_visited = 0;      // 讀到的 leaf 數 (≈ page reads)
    uint64_t children_pruned = 0;   // 被內部節點下界剪掉的子樹數
    uint64_t entries_scanned = 0;   // 在 leaf 內被檢查的 entry 數
    uint64_t pruned_by_key = 0;     // 被「L 維 key 向量」下界濾掉
    uint64_t pruned_by_sig = 0;     // 被「signature」下界濾掉 (Bed+ 才有)
    uint64_t len_skipped = 0;       // 長度差 > tau 直接略過
    uint64_t dp_calls = 0;          // 真正跑 DP 驗證的次數
    uint64_t results = 0;
    uint64_t nodes() const { return internal_visited + leaf_visited; }
    void add(const QueryStats& o) {
        internal_visited += o.internal_visited; leaf_visited += o.leaf_visited;
        children_pruned += o.children_pruned; entries_scanned += o.entries_scanned;
        pruned_by_key += o.pruned_by_key; pruned_by_sig += o.pruned_by_sig;
        len_skipped += o.len_skipped; dp_calls += o.dp_calls; results += o.results;
    }
};

struct StorageInfo {
    size_t leaves, internals, height, entries;
    size_t leaf_entry_bytes, leaf_capacity, internal_capacity;
    size_t total_pages() const { return leaves + internals; }
};

// signature 下界：Eq.(4) 套用在 sig 維向量，除以 n 後無條件進位
inline int sig_lower_bound(const uint32_t* sq, const uint8_t* sv, int S, int n) {
    uint32_t s1 = 0, s2 = 0;
    for (int d = 0; d < S; ++d) {
        uint32_t a = sq[d], b = sv[d];
        if (a > b) s1 += a - b; else s2 += b - a;
    }
    uint32_t m = s1 > s2 ? s1 : s2;
    return (int)((m + n - 1) / n);
}

// 兩個 signature 之間的下界 (join 用)
inline int sig_pair_lower_bound(const uint8_t* a, const uint8_t* b, int S, int n) {
    uint32_t s1 = 0, s2 = 0;
    for (int d = 0; d < S; ++d) {
        if (a[d] > b[d]) s1 += (uint32_t)(a[d] - b[d]); else s2 += (uint32_t)(b[d] - a[d]);
    }
    uint32_t m = s1 > s2 ? s1 : s2;
    return (int)((m + n - 1) / n);
}

typedef std::pair<int, uint32_t> DistId;     // (編輯距離, 字串 id)
typedef std::pair<uint32_t, uint32_t> IdPair;  // join 結果 (id1, id2)

class BedTree {
public:
    explicit BedTree(const BedConfig& cfg)
        : cfg_(fix(cfg)), z_(cfg_.L, cfg_.B), tree_(0, 0) {
        if (cfg_.sig < 0 || cfg_.sig > kMaxSig) throw std::invalid_argument("sig must be 0..64");
        size_t key_bytes = (size_t)(z_.T + 7) / 8;
        leaf_entry_bytes_ = key_bytes + 4 + cfg_.string_bytes + (size_t)cfg_.sig;
        size_t internal_entry_bytes = 2 * key_bytes + 8;
        tree_ = BPlusTree<Entry>(std::max<size_t>(2, cfg_.page_bytes / leaf_entry_bytes_),
                                 std::max<size_t>(3, cfg_.page_bytes / internal_entry_bytes));
    }

    const BedConfig& config() const { return cfg_; }
    const ZOrder& zorder() const { return z_; }
    size_t size() const { return tree_.size(); }
    const BPlusTree<Entry>& tree() const { return tree_; }

    // 批次建樹 (排序後 bulk load)
    void build(const std::vector<std::string>& data) {
        strs_ = data;
        alive_.assign(data.size(), 1);
        std::vector<Entry> es;
        es.reserve(data.size());
        for (size_t i = 0; i < data.size(); ++i) es.push_back(make_entry((uint32_t)i, data[i]));
        std::sort(es.begin(), es.end(), [](const Entry& a, const Entry& b) {
            return BPlusTree<Entry>::kid(a) < BPlusTree<Entry>::kid(b);
        });
        tree_.bulk_load(es, cfg_.fill);
    }

    uint32_t insert(const std::string& s) {
        uint32_t id = (uint32_t)strs_.size();
        strs_.push_back(s);
        alive_.push_back(1);
        tree_.insert(make_entry(id, s));
        return id;
    }

    bool erase(uint32_t id) {
        if (id >= strs_.size() || !alive_[id]) return false;
        Entry e = make_entry(id, strs_[id]);
        if (!tree_.erase(KeyId(e.key, id))) return false;
        alive_[id] = 0;
        return true;
    }

    const std::string& str(uint32_t id) const { return strs_[id]; }
    bool alive(uint32_t id) const { return id < alive_.size() && alive_[id]; }
    size_t total_ids() const { return strs_.size(); }

    // 範圍查詢：回傳所有 ED(q, s) <= tau 的字串 id (遞增排序)
    std::vector<uint32_t> range_query(const std::string& q, int tau, QueryStats* st = nullptr) const {
        QueryStats local;
        QueryStats& S = st ? *st : local;
        Ctx c;
        c.q = &q;
        c.tau = tau;
        StringMapper::two_resolution(q, cfg_.n, cfg_.L, cfg_.sig, c.vq, c.sq);
        c.lb.resize(cfg_.L);
        c.ub.resize(cfg_.L);
        c.pt.resize(cfg_.L);
        std::vector<uint32_t> out;
        search(tree_.root(), c, out, S);
        std::sort(out.begin(), out.end());
        S.results += out.size();
        return out;
    }

    // 對照組：不用索引，逐一驗證 (length filter + DP)
    std::vector<uint32_t> scan_query(const std::string& q, int tau, QueryStats* st = nullptr) const {
        QueryStats local;
        QueryStats& S = st ? *st : local;
        std::vector<uint32_t> out;
        for (size_t i = 0; i < strs_.size(); ++i) {
            if (!alive_[i]) continue;
            ++S.entries_scanned;
            if (std::abs((int)strs_[i].size() - (int)q.size()) > tau) { ++S.len_skipped; continue; }
            ++S.dp_calls;
            if (verify_ed(q, strs_[i], tau) <= tau) out.push_back((uint32_t)i);
        }
        S.results += out.size();
        return out;
    }

    // ------------------------------------------------------------------
    // Top-k 查詢 (論文 Algorithm 4)：用 max-heap 保留目前最好的 k 個，
    // 並把 heap 頂端的距離當作動態門檻 τ，下界 > τ 的子樹直接剪掉。
    //   best_first = false : 論文原版，子節點依 key 順序走訪
    //   best_first = true  : 同一個演算法，但每個節點先走下界最小的子節點
    //                        (門檻較早變小，是我加的小變化，結果相同)
    // 回傳 (距離, id)，依 (距離, id) 遞增排序。與 k 個之外距離相同者的取捨是任意的。
    std::vector<DistId> topk_query(const std::string& q, size_t k, QueryStats* st = nullptr,
                                   bool best_first = false) const {
        QueryStats local;
        QueryStats& S = st ? *st : local;
        std::vector<DistId> out;
        if (k == 0 || tree_.size() == 0) return out;
        Ctx c;
        c.q = &q;
        c.tau = 0;
        StringMapper::two_resolution(q, cfg_.n, cfg_.L, cfg_.sig, c.vq, c.sq);
        c.lb.resize(cfg_.L);
        c.ub.resize(cfg_.L);
        c.pt.resize(cfg_.L);
        TopK tk;
        tk.k = k;
        topk_search(tree_.root(), c, tk, S, best_first);
        while (!tk.h.empty()) { out.push_back(tk.h.top()); tk.h.pop(); }
        std::sort(out.begin(), out.end());
        S.results += out.size();
        return out;
    }

    // 對照組：不用索引，逐一計算 (仍用動態門檻與長度預檢)
    std::vector<DistId> scan_topk(const std::string& q, size_t k, QueryStats* st = nullptr) const {
        QueryStats local;
        QueryStats& S = st ? *st : local;
        std::vector<DistId> out;
        if (k == 0) return out;
        TopK tk;
        tk.k = k;
        for (size_t i = 0; i < strs_.size(); ++i) {
            if (!alive_[i]) continue;
            ++S.entries_scanned;
            int lim = tk.limit();
            if (lim < 0) break;
            if (std::abs((int)strs_[i].size() - (int)q.size()) > lim) { ++S.len_skipped; continue; }
            int cap = (int)std::max(q.size(), strs_[i].size());
            int t = std::min(lim, cap);
            ++S.dp_calls;
            int d = verify_ed(q, strs_[i], t);
            if (d <= t) tk.offer(d, (uint32_t)i);
        }
        while (!tk.h.empty()) { out.push_back(tk.h.top()); tk.h.pop(); }
        std::sort(out.begin(), out.end());
        S.results += out.size();
        return out;
    }

    // ------------------------------------------------------------------
    // All-pairs join (論文 Algorithm 5)：找出 ED(s1, s2) <= tau 的所有字串對。
    //   other 是 *this 本身 → 自我 join，只回傳 id1 < id2 的配對
    //   other 是另一棵樹   → 兩個集合的 join，回傳 (this 的 id, other 的 id)
    // 兩棵樹的 n / L / B / sig 必須相同。依賴 pairwise lower bounding：
    // 節點對的 key 區間之間的下界 > tau 就整對剪掉。
    // 統計欄位在 join 中的意義：internal_visited / leaf_visited 是「節點對」數，
    // entries_scanned 是葉子內檢查過的 entry 對數。
    std::vector<IdPair> join(const BedTree& other, int tau, QueryStats* st = nullptr) const {
        if (other.cfg_.n != cfg_.n || other.cfg_.L != cfg_.L || other.cfg_.B != cfg_.B ||
            other.cfg_.sig != cfg_.sig)
            throw std::invalid_argument("join: both trees need the same n/L/B/sig");
        QueryStats local;
        QueryStats& S = st ? *st : local;
        std::vector<IdPair> out;
        if (tree_.size() == 0 || other.tree_.size() == 0) return out;
        join_rec(tree_.root(), other, other.tree_.root(), tau, &other == this, out, S);
        std::sort(out.begin(), out.end());
        S.results += out.size();
        return out;
    }

    // 對照組：雙迴圈逐對驗證 (長度預檢 + DP)
    std::vector<IdPair> scan_join(const BedTree& other, int tau, QueryStats* st = nullptr) const {
        QueryStats local;
        QueryStats& S = st ? *st : local;
        bool self = (&other == this);
        std::vector<IdPair> out;
        for (size_t i = 0; i < strs_.size(); ++i) {
            if (!alive_[i]) continue;
            for (size_t j = self ? i + 1 : 0; j < other.strs_.size(); ++j) {
                if (!other.alive_[j]) continue;
                ++S.entries_scanned;
                if (std::abs((int)strs_[i].size() - (int)other.strs_[j].size()) > tau) { ++S.len_skipped; continue; }
                ++S.dp_calls;
                if (verify_ed(strs_[i], other.strs_[j], tau) <= tau) out.push_back(IdPair((uint32_t)i, (uint32_t)j));
            }
        }
        S.results += out.size();
        return out;
    }

    StorageInfo storage() const {
        StorageInfo s;
        tree_.count_nodes(&s.leaves, &s.internals);
        s.height = (size_t)tree_.height();
        s.entries = tree_.size();
        s.leaf_entry_bytes = leaf_entry_bytes_;
        s.leaf_capacity = tree_.leaf_capacity();
        s.internal_capacity = tree_.internal_capacity();
        return s;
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

private:
    struct Ctx {
        const std::string* q;
        int tau;
        std::vector<uint32_t> vq, sq, lb, ub, pt;
    };

    // top-k 的狀態：max-heap，頂端是目前第 k 好 (最差) 的距離
    struct TopK {
        size_t k = 0;
        std::priority_queue<DistId> h;
        // 還能被接受的最大距離：heap 滿時，必須「嚴格比第 k 名更好」
        int limit() const { return h.size() < k ? INT_MAX / 2 : h.top().first - 1; }
        void offer(int d, uint32_t id) { h.push(DistId(d, id)); if (h.size() > k) h.pop(); }
    };

    void topk_search(const BPlusTree<Entry>::Node* nd, Ctx& c, TopK& tk, QueryStats& S, bool best_first) const {
        const std::string& q = *c.q;
        if (nd->leaf) {
            ++S.leaf_visited;
            for (size_t i = 0; i < nd->entries.size(); ++i) {
                const Entry& e = nd->entries[i];
                ++S.entries_scanned;
                int lim = tk.limit();
                if (lim < 0) return;
                z_.decode(e.key, c.pt.data());
                if (z_.lower_bound_ed(c.vq.data(), c.pt.data(), c.pt.data(), cfg_.n) > lim) { ++S.pruned_by_key; continue; }
                if (cfg_.sig > 0 && e.has_sig &&
                    sig_lower_bound(c.sq.data(), e.sig, cfg_.sig, cfg_.n) > lim) { ++S.pruned_by_sig; continue; }
                const std::string& s = strs_[e.id];
                if (std::abs((int)s.size() - (int)q.size()) > lim) { ++S.len_skipped; continue; }
                int cap = (int)std::max(q.size(), s.size());  // 編輯距離不可能超過較長字串的長度
                int t = std::min(lim, cap);
                ++S.dp_calls;
                int d = verify_ed(q, s, t);
                if (d <= t) tk.offer(d, e.id);
            }
            return;
        }
        ++S.internal_visited;
        const size_t m = nd->kids.size();
        std::vector<int> lbv(m);
        std::vector<size_t> ord(m);
        for (size_t i = 0; i < m; ++i) {
            z_.bounds(nd->kids[i].lo.key, nd->kids[i].hi.key, c.lb.data(), c.ub.data());
            lbv[i] = z_.lower_bound_ed(c.vq.data(), c.lb.data(), c.ub.data(), cfg_.n);
            ord[i] = i;
        }
        if (best_first)
            std::stable_sort(ord.begin(), ord.end(), [&](size_t a, size_t b) { return lbv[a] < lbv[b]; });
        for (size_t oi = 0; oi < m; ++oi) {
            size_t i = ord[oi];
            if (lbv[i] > tk.limit()) { ++S.children_pruned; continue; }  // 門檻會隨時間變小，所以每次重新檢查
            topk_search(nd->kids[i].node.get(), c, tk, S, best_first);
        }
    }

    // join：節點 a (屬於本樹) 與節點 b (屬於 other) 的遞迴展開
    void join_rec(const BPlusTree<Entry>::Node* a, const BedTree& other, const BPlusTree<Entry>::Node* b,
                  int tau, bool self, std::vector<IdPair>& out, QueryStats& S) const {
        const int L = cfg_.L;
        if (a->leaf && b->leaf) { join_leaves(a, other, b, tau, self, out, S); return; }
        ++S.internal_visited;
        // 取出雙方要展開的「子區間」每維的 lb/ub；葉子那一側視為只有自己一個區間
        std::vector<uint32_t> la, ua, lb2, ub2;
        size_t na = 1, nb = 1;
        if (!a->leaf) {
            na = a->kids.size();
            la.resize(na * L); ua.resize(na * L);
            for (size_t i = 0; i < na; ++i)
                z_.bounds(a->kids[i].lo.key, a->kids[i].hi.key, &la[i * L], &ua[i * L]);
        } else {
            la.resize(L); ua.resize(L);
            z_.bounds(BPlusTree<Entry>::node_lo(a).key, BPlusTree<Entry>::node_hi(a).key, &la[0], &ua[0]);
        }
        if (!b->leaf) {
            nb = b->kids.size();
            lb2.resize(nb * L); ub2.resize(nb * L);
            for (size_t j = 0; j < nb; ++j)
                other.z_.bounds(b->kids[j].lo.key, b->kids[j].hi.key, &lb2[j * L], &ub2[j * L]);
        } else {
            lb2.resize(L); ub2.resize(L);
            other.z_.bounds(BPlusTree<Entry>::node_lo(b).key, BPlusTree<Entry>::node_hi(b).key, &lb2[0], &ub2[0]);
        }
        const bool same = self && a == b;  // 同一個節點對自己：只看 i <= j，避免重複
        for (size_t i = 0; i < na; ++i)
            for (size_t j = same ? i : 0; j < nb; ++j) {
                if (z_.pair_lower_bound_ed(&la[i * L], &ua[i * L], &lb2[j * L], &ub2[j * L], cfg_.n) > tau) {
                    ++S.children_pruned;
                    continue;
                }
                join_rec(a->leaf ? a : a->kids[i].node.get(), other, b->leaf ? b : b->kids[j].node.get(), tau, self, out, S);
            }
    }

    void join_leaves(const BPlusTree<Entry>::Node* a, const BedTree& other, const BPlusTree<Entry>::Node* b,
                     int tau, bool self, std::vector<IdPair>& out, QueryStats& S) const {
        ++S.leaf_visited;
        const int L = cfg_.L;
        const size_t na = a->entries.size(), nb = b->entries.size();
        const bool same = self && a == b;
        std::vector<uint32_t> va(na * L), vb;
        for (size_t i = 0; i < na; ++i) z_.decode(a->entries[i].key, &va[i * L]);
        if (!same) {
            vb.resize(nb * L);
            for (size_t j = 0; j < nb; ++j) other.z_.decode(b->entries[j].key, &vb[j * L]);
        }
        const std::vector<uint32_t>& vbr = same ? va : vb;
        for (size_t i = 0; i < na; ++i) {
            const Entry& ea = a->entries[i];
            for (size_t j = same ? i + 1 : 0; j < nb; ++j) {
                const Entry& eb = b->entries[j];
                ++S.entries_scanned;
                if (z_.pair_lower_bound_ed(&va[i * L], &va[i * L], &vbr[j * L], &vbr[j * L], cfg_.n) > tau) {
                    ++S.pruned_by_key;
                    continue;
                }
                if (cfg_.sig > 0 && ea.has_sig && eb.has_sig &&
                    sig_pair_lower_bound(ea.sig, eb.sig, cfg_.sig, cfg_.n) > tau) {
                    ++S.pruned_by_sig;
                    continue;
                }
                const std::string& s1 = strs_[ea.id];
                const std::string& s2 = other.strs_[eb.id];
                if (std::abs((int)s1.size() - (int)s2.size()) > tau) { ++S.len_skipped; continue; }
                ++S.dp_calls;
                if (verify_ed(s1, s2, tau) <= tau) {
                    if (self) out.push_back(IdPair(std::min(ea.id, eb.id), std::max(ea.id, eb.id)));
                    else out.push_back(IdPair(ea.id, eb.id));
                }
            }
        }
    }

    static BedConfig fix(BedConfig c) {
        if (c.B == 0) c.B = ZOrder::default_bits(c.L);
        return c;
    }

    void search(const BPlusTree<Entry>::Node* nd, Ctx& c, std::vector<uint32_t>& out, QueryStats& S) const {
        const std::string& q = *c.q;
        if (nd->leaf) {
            ++S.leaf_visited;
            for (size_t i = 0; i < nd->entries.size(); ++i) {
                const Entry& e = nd->entries[i];
                ++S.entries_scanned;
                // 第一層：由 key 還原 L 維向量 (精確值，飽和維除外) 算下界
                z_.decode(e.key, c.pt.data());
                if (z_.lower_bound_ed(c.vq.data(), c.pt.data(), c.pt.data(), cfg_.n) > c.tau) {
                    ++S.pruned_by_key;
                    continue;
                }
                // 第二層 (Bed+ 專有)：高維 signature 下界
                if (cfg_.sig > 0 && e.has_sig &&
                    sig_lower_bound(c.sq.data(), e.sig, cfg_.sig, cfg_.n) > c.tau) {
                    ++S.pruned_by_sig;
                    continue;
                }
                const std::string& s = strs_[e.id];
                if (std::abs((int)s.size() - (int)q.size()) > c.tau) { ++S.len_skipped; continue; }
                ++S.dp_calls;
                if (verify_ed(q, s, c.tau) <= c.tau) out.push_back(e.id);
            }
            return;
        }
        ++S.internal_visited;
        for (size_t i = 0; i < nd->kids.size(); ++i) {
            const auto& k = nd->kids[i];
            z_.bounds(k.lo.key, k.hi.key, c.lb.data(), c.ub.data());
            if (z_.lower_bound_ed(c.vq.data(), c.lb.data(), c.ub.data(), cfg_.n) > c.tau) {
                ++S.children_pruned;
                continue;
            }
            search(k.node.get(), c, out, S);
        }
    }

    BedConfig cfg_;
    ZOrder z_;
    BPlusTree<Entry> tree_;
    size_t leaf_entry_bytes_;
    std::vector<std::string> strs_;
    std::vector<char> alive_;
};

}  // namespace bed

#endif
