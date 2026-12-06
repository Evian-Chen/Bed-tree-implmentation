// BufferPool：固定容量的 page 快取 (LRU)，位於 Pager 之上。
//   pin(id)     取得 page 的記憶體位址 (不在快取就讀入)，使用期間不會被換出
//   unpin(id,d) 用完歸還；d=true 代表內容被修改過 (之後會寫回)
//   new_page()  配置新頁並 pin
//   flush_all() 把所有 dirty 頁寫回；drop_all() 寫回並清空快取 (用來做 cold-cache 實驗)
// capacity_pages==0 表示不限容量 (全部留在記憶體)。
// 統計：hits/misses；真正的 I/O 次數看 Pager::reads()/writes()。
#ifndef BED_BUFFERPOOL_H
#define BED_BUFFERPOOL_H

#include <list>
#include <unordered_map>
#include <vector>

#include "Pager.h"

namespace bed {

class BufferPool {
public:
    BufferPool(Pager* pager, size_t capacity_pages)
        : pg_(pager), cap_(capacity_pages), hits_(0), misses_(0) {}

    ~BufferPool() {
        try { flush_all(); } catch (...) {}
        for (size_t i = 0; i < chunks_.size(); ++i) aligned_free_bytes(chunks_[i]);
    }

    Pager* pager() { return pg_; }
    uint32_t page_size() const { return pg_->page_size(); }
    size_t capacity() const { return cap_; }
    size_t resident() const { return map_.size(); }
    uint64_t hits() const { return hits_; }
    uint64_t misses() const { return misses_; }
    void reset_counters() { hits_ = 0; misses_ = 0; pg_->reset_counters(); }

    uint8_t* pin(uint32_t id) {
        typename Map::iterator it = map_.find(id);
        if (it != map_.end()) {
            ++hits_;
            Frame& f = it->second;
            ++f.pins;
            touch(f);
            return f.buf;
        }
        ++misses_;
        uint8_t* b = get_frame();
        try {
            pg_->read(id, b);
        } catch (...) {
            free_.push_back(b);
            throw;
        }
        return install(id, b, false);
    }

    void unpin(uint32_t id, bool dirty) {
        typename Map::iterator it = map_.find(id);
        if (it == map_.end() || it->second.pins <= 0) throw IoError("BufferPool: unpin of a page that is not pinned");
        it->second.pins--;
        if (dirty) it->second.dirty = true;
    }

    // 配置新頁 (全 0)，已 pin 且標記 dirty
    uint8_t* new_page(uint32_t* id_out) {
        uint8_t* b = get_frame();
        std::memset(b, 0, pg_->page_size());
        uint32_t id;
        try {
            id = pg_->allocate();
        } catch (...) {
            free_.push_back(b);
            throw;
        }
        *id_out = id;
        return install(id, b, true);
    }

    void flush_all() {
        for (typename Map::iterator it = map_.begin(); it != map_.end(); ++it) write_back(it->first, it->second);
        pg_->flush();
    }

    // 寫回並清空快取。所有頁都必須已 unpin。
    void drop_all() {
        flush_all();
        for (typename Map::iterator it = map_.begin(); it != map_.end(); ++it) {
            if (it->second.pins != 0) throw IoError("BufferPool: drop_all with pinned pages");
            free_.push_back(it->second.buf);
        }
        map_.clear();
        lru_.clear();
    }

private:
    struct Frame {
        uint8_t* buf;
        int pins;
        bool dirty;
        std::list<uint32_t>::iterator pos;
    };
    typedef std::unordered_map<uint32_t, Frame> Map;

    void touch(Frame& f) {
        lru_.splice(lru_.begin(), lru_, f.pos);  // 最近使用放最前面
    }

    uint8_t* install(uint32_t id, uint8_t* b, bool dirty) {
        lru_.push_front(id);
        Frame f;
        f.buf = b;
        f.pins = 1;
        f.dirty = dirty;
        f.pos = lru_.begin();
        map_[id] = f;
        return b;
    }

    void write_back(uint32_t id, Frame& f) {
        if (f.dirty) {
            pg_->write(id, f.buf);
            f.dirty = false;
        }
    }

    uint8_t* get_frame() {
        if (cap_ > 0 && map_.size() >= cap_) evict_one();
        if (free_.empty()) grow();
        uint8_t* b = free_.back();
        free_.pop_back();
        return b;
    }

    // 從最久未使用的開始找一個沒被 pin 的頁換出；全部都被 pin 就允許暫時超過容量
    void evict_one() {
        for (std::list<uint32_t>::reverse_iterator r = lru_.rbegin(); r != lru_.rend(); ++r) {
            typename Map::iterator it = map_.find(*r);
            if (it->second.pins > 0) continue;
            write_back(it->first, it->second);
            free_.push_back(it->second.buf);
            lru_.erase(it->second.pos);
            map_.erase(it);
            return;
        }
    }

    void grow() {
        const size_t per = 64;  // 每次配置 64 頁
        uint8_t* c = aligned_alloc_bytes(per * pg_->page_size());
        chunks_.push_back(c);
        for (size_t i = 0; i < per; ++i) free_.push_back(c + i * pg_->page_size());
    }

    Pager* pg_;
    size_t cap_;
    uint64_t hits_, misses_;
    Map map_;
    std::list<uint32_t> lru_;
    std::vector<uint8_t*> free_;
    std::vector<uint8_t*> chunks_;
};

}  // namespace bed

#endif
