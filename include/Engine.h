// Engine：同一個介面包住「磁碟版 PagedBedTree」與「記憶體版 BedTree」。
//
//   storage = "mem"     只用記憶體版 (預設，行為與以前完全相同)
//   storage = "disk"    用磁碟版：索引與 heap 各是一個暫存檔 (結束時自動刪除)
//   storage = "memdisk" 走磁碟版的分頁程式碼，但 page 放記憶體 (測試用，不碰磁碟)
//
// 自動退回 (fallback=true)：磁碟版在建檔、建樹或更新、查詢時丟出 IoError
// (開不了檔、磁碟滿、單一字串比一頁還長...) 就改用記憶體版重建並繼續，
// 可用 fell_back() / fallback_reason() 查詢。退回需要 Engine 保留一份字串 (keep_copy)。
#ifndef BED_ENGINE_H
#define BED_ENGINE_H

#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "BedTree.h"
#include "Cli.h"
#include "PagedBedTree.h"

namespace bed {

struct EngineOptions {
    std::string storage = "mem";   // "mem" | "disk" | "memdisk"
    std::string workdir;           // 暫存檔放哪裡；空字串 = 系統暫存目錄 (不要放在 OneDrive 等同步資料夾)
    size_t pool_pages = 0;         // 樹檔 buffer pool 容量 (page 數)；0 = 不限 (全部可留在記憶體)
    size_t heap_pool_pages = 0;    // heap 檔 buffer pool 容量；0 = 同 pool_pages
    bool direct_io = false;        // 繞過作業系統檔案快取 (盡力而為)
    bool fallback = true;          // 磁碟失敗時退回記憶體版
    bool keep_copy = true;         // 保留字串副本 (退回記憶體版需要；大型實驗可關閉)
};

struct EngineStorage {
    bool disk = false;
    size_t tree_pages = 0, heap_pages = 0, leaves = 0, internals = 0, height = 0, entries = 0;
    size_t page_bytes = 0;
    uint64_t bytes() const { return (uint64_t)(tree_pages + heap_pages) * page_bytes; }
};

class Engine {
public:
    Engine(const BedConfig& cfg, const EngineOptions& opt) : cfg_(cfg), opt_(opt), fell_back_(false) {
        if (opt.storage != "mem" && opt.storage != "disk" && opt.storage != "memdisk")
            throw std::invalid_argument("storage must be mem, disk or memdisk");
    }

    bool is_disk() const { return p_.get() != nullptr; }
    bool fell_back() const { return fell_back_; }
    const std::string& fallback_reason() const { return reason_; }
    PagedBedTree* paged() { return p_.get(); }
    BedTree* memory() { return m_.get(); }
    const BedConfig& config() const { return cfg_; }
    const EngineOptions& options() const { return opt_; }
    bool direct_effective() const { return direct_effective_; }

    void build(const std::vector<std::string>& data) {
        if (opt_.keep_copy) {
            data_ = data;
            alive_.assign(data.size(), 1);
        }
        if (opt_.storage == "mem") { build_memory(data); return; }
        try {
            open_disk();
            p_->build(data);
        } catch (const IoError& e) {
            if (!opt_.fallback) { close_disk(); throw; }
            close_disk();
            fell_back_ = true;
            reason_ = e.what();
            build_memory(data);
        }
    }

    // 取回字串 (磁碟版由 heap 檔讀取)
    std::string str(uint32_t id) { return p_ ? p_->str(id) : m_->str(id); }

    size_t size() const { return p_ ? p_->size() : (m_ ? m_->size() : 0); }

    uint32_t insert(const std::string& s) {
        if (opt_.keep_copy) { data_.push_back(s); alive_.push_back(1); }
        try {
            return p_ ? p_->insert(s) : m_->insert(s);
        } catch (const IoError& e) {
            if (!opt_.fallback || !p_) throw;
            to_memory(e.what());  // 記憶體樹由 data_ 重建，其中已包含剛加入的這個字串
            return (uint32_t)(data_.size() - 1);
        }
    }

    bool erase(uint32_t id) {
        bool r = run([&]() -> bool { return p_ ? p_->erase(id) : m_->erase(id); });
        if (r && opt_.keep_copy && id < alive_.size()) alive_[id] = 0;
        return r;
    }

    std::vector<uint32_t> range_query(const std::string& q, int tau, QueryStats* st = nullptr) {
        return run([&]() { return p_ ? p_->range_query(q, tau, st) : m_->range_query(q, tau, st); });
    }
    std::vector<uint32_t> scan_query(const std::string& q, int tau, QueryStats* st = nullptr) {
        return run([&]() { return p_ ? p_->scan_query(q, tau, st) : m_->scan_query(q, tau, st); });
    }
    std::vector<DistId> topk_query(const std::string& q, size_t k, QueryStats* st = nullptr, bool best_first = false) {
        return run([&]() { return p_ ? p_->topk_query(q, k, st, best_first) : m_->topk_query(q, k, st, best_first); });
    }
    std::vector<DistId> scan_topk(const std::string& q, size_t k, QueryStats* st = nullptr) {
        return run([&]() { return p_ ? p_->scan_topk(q, k, st) : m_->scan_topk(q, k, st); });
    }
    std::vector<IdPair> join(Engine& other, int tau, QueryStats* st = nullptr) {
        unify(other);
        return run([&]() {
            return p_ ? p_->join(*other.p_, tau, st) : m_->join(*other.m_, tau, st);
        });
    }
    std::vector<IdPair> scan_join(Engine& other, int tau, QueryStats* st = nullptr) {
        unify(other);
        return run([&]() {
            return p_ ? p_->scan_join(*other.p_, tau, st) : m_->scan_join(*other.m_, tau, st);
        });
    }

    // I/O 統計與快取控制 (記憶體版全為 0 / 無作用)
    IoStats io() const { return p_ ? p_->io() : IoStats(); }
    void reset_io() { if (p_) p_->reset_io(); }
    void drop_cache() { if (p_) p_->drop_cache(); }

    EngineStorage storage() const {
        EngineStorage s;
        if (p_) {
            PagedStorage ps = p_->storage();
            s.disk = true;
            s.tree_pages = ps.tree_pages; s.heap_pages = ps.heap_pages;
            s.leaves = ps.leaves; s.internals = ps.internals; s.height = ps.height; s.entries = ps.entries;
            s.page_bytes = cfg_.page_bytes;
        } else if (m_) {
            StorageInfo si = m_->storage();
            s.tree_pages = si.total_pages(); s.leaves = si.leaves; s.internals = si.internals;
            s.height = si.height; s.entries = si.entries; s.page_bytes = cfg_.page_bytes;
        }
        return s;
    }

private:
    void build_memory(const std::vector<std::string>& data) {
        m_.reset(new BedTree(cfg_));
        m_->build(data);
    }

    static std::string temp_dir() {
#ifdef _WIN32
        char buf[MAX_PATH + 2];
        DWORD n = GetTempPathA(MAX_PATH, buf);
        if (n == 0 || n > MAX_PATH) return ".";
        return std::string(buf, n);
#else
        return "/tmp/";
#endif
    }

    void open_disk() {
        static int counter = 0;
        const uint32_t ps = (uint32_t)cfg_.page_bytes;
        size_t heap_pool = opt_.heap_pool_pages ? opt_.heap_pool_pages : opt_.pool_pages;
        if (opt_.storage == "memdisk") {
            tpg_.reset(new MemoryPager(ps));
            hpg_.reset(new MemoryPager(ps));
        } else {
            std::string dir = opt_.workdir.empty() ? temp_dir() : opt_.workdir;
            if (!dir.empty() && dir[dir.size() - 1] != '/' && dir[dir.size() - 1] != '\\') dir += "/";
#ifdef _WIN32
            long pid = (long)GetCurrentProcessId();
#else
            long pid = (long)getpid();
#endif
            std::string base = dir + "bedtree_" + itos(pid) + "_" + itos(counter++);
            FilePager* tf = new FilePager(base + ".idx", ps, true, opt_.direct_io);
            tf->set_delete_on_close(true);
            tpg_.reset(tf);
            direct_effective_ = tf->direct_effective();
            FilePager* hf = new FilePager(base + ".heap", ps, true, opt_.direct_io);
            hf->set_delete_on_close(true);
            hpg_.reset(hf);
        }
        p_.reset(new PagedBedTree(cfg_, tpg_.get(), hpg_.get(), opt_.pool_pages, heap_pool));
    }

    void close_disk() {
        p_.reset();  // 先關樹 (會寫回)，再關 pager (刪檔)
        tpg_.reset();
        hpg_.reset();
    }

    void to_memory(const char* why) {
        if (!opt_.keep_copy) throw IoError(std::string("disk failure and no copy kept to fall back on: ") + why);
        close_disk();
        m_.reset(new BedTree(cfg_));
        m_->build(data_);
        for (size_t i = 0; i < alive_.size(); ++i)
            if (!alive_[i]) m_->erase((uint32_t)i);
        fell_back_ = true;
        reason_ = why;
        std::fprintf(stderr, "[Engine] disk storage failed (%s) -> continuing with the in-memory tree\n", why);
    }

    // join 的兩邊必須同為磁碟版或同為記憶體版：不同就把磁碟那一邊轉成記憶體
    void unify(Engine& o) {
        if (is_disk() == o.is_disk()) return;
        if (is_disk()) to_memory("join with an in-memory engine");
        else o.to_memory("join with an in-memory engine");
    }

    // 執行一個操作；磁碟版丟 IoError 時退回記憶體版後重做 (此時記憶體樹的狀態與操作前一致)
    template <class F>
    auto run(F f) -> decltype(f()) {
        try {
            return f();
        } catch (const IoError& e) {
            if (!opt_.fallback || !p_) throw;
            to_memory(e.what());
            return f();
        }
    }

    BedConfig cfg_;
    EngineOptions opt_;
    bool fell_back_;
    bool direct_effective_ = false;
    std::string reason_;
    std::vector<std::string> data_;
    std::vector<char> alive_;
    std::unique_ptr<Pager> tpg_, hpg_;
    std::unique_ptr<PagedBedTree> p_;
    std::unique_ptr<BedTree> m_;
};

}  // namespace bed

#endif
