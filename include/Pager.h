// Pager：以「固定大小的 page」為單位讀寫儲存體。
//   MemoryPager : page 放在記憶體 (測試用，也是沒有磁碟時的後備)
//   FilePager   : page 放在磁碟檔案；Windows 用 Win32 API，其他系統用 pread/pwrite
// 所有讀寫都是整頁；reads()/writes() 計算「實際送到儲存體」的次數。
#ifndef BED_PAGER_H
#define BED_PAGER_H

#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/types.h>
#include <unistd.h>
#endif

namespace bed {

// I/O 錯誤 (開檔失敗、磁碟已滿...)。上層可據此退回記憶體版。
struct IoError : public std::runtime_error {
    explicit IoError(const std::string& m) : std::runtime_error(m) {}
};

// 配置 4096 對齊的緩衝區 (direct I/O 要求緩衝區位址與大小都對齊)
inline uint8_t* aligned_alloc_bytes(size_t bytes) {
#ifdef _WIN32
    void* p = VirtualAlloc(NULL, bytes, MEM_COMMIT | MEM_RESERVE, PAGE_READWRITE);
    if (!p) throw IoError("VirtualAlloc failed (out of memory?)");
    return static_cast<uint8_t*>(p);
#else
    void* p = NULL;
    if (posix_memalign(&p, 4096, bytes) != 0) throw IoError("posix_memalign failed (out of memory?)");
    return static_cast<uint8_t*>(p);
#endif
}

inline void aligned_free_bytes(uint8_t* p) {
    if (!p) return;
#ifdef _WIN32
    VirtualFree(p, 0, MEM_RELEASE);
#else
    free(p);
#endif
}

class Pager {
public:
    explicit Pager(uint32_t page_size) : ps_(page_size), reads_(0), writes_(0) {}
    virtual ~Pager() {}
    uint32_t page_size() const { return ps_; }
    virtual uint32_t num_pages() const = 0;
    virtual uint32_t allocate() = 0;  // 新增一頁 (內容視為全 0)，回傳頁號
    virtual void read(uint32_t id, uint8_t* buf) = 0;
    virtual void write(uint32_t id, const uint8_t* buf) = 0;
    virtual void flush() {}
    virtual bool is_disk() const = 0;
    uint64_t reads() const { return reads_; }
    uint64_t writes() const { return writes_; }
    void reset_counters() { reads_ = 0; writes_ = 0; }

protected:
    uint32_t ps_;
    uint64_t reads_, writes_;
};

class MemoryPager : public Pager {
public:
    explicit MemoryPager(uint32_t page_size) : Pager(page_size) {}
    uint32_t num_pages() const { return (uint32_t)pages_.size(); }
    uint32_t allocate() {
        pages_.push_back(std::vector<uint8_t>(ps_, 0));
        return (uint32_t)pages_.size() - 1;
    }
    void read(uint32_t id, uint8_t* buf) {
        if (id >= pages_.size()) throw IoError("MemoryPager: read past end");
        std::memcpy(buf, pages_[id].data(), ps_);
        ++reads_;
    }
    void write(uint32_t id, const uint8_t* buf) {
        if (id >= pages_.size()) throw IoError("MemoryPager: write past end");
        std::memcpy(pages_[id].data(), buf, ps_);
        ++writes_;
    }
    bool is_disk() const { return false; }

private:
    std::vector<std::vector<uint8_t> > pages_;
};

class FilePager : public Pager {
public:
    // create=true：建立 (覆蓋) 新檔；false：開啟既有檔案。
    // direct_io=true：要求繞過作業系統檔案快取 (Windows: FILE_FLAG_NO_BUFFERING)；
    //   失敗時自動改用一般 I/O，可用 direct_effective() 查詢實際結果。
    FilePager(const std::string& path, uint32_t page_size, bool create, bool direct_io)
        : Pager(page_size), path_(path), n_(0), direct_(false), delete_on_close_(false) {
#ifdef _WIN32
        DWORD disp = create ? CREATE_ALWAYS : OPEN_EXISTING;
        h_ = INVALID_HANDLE_VALUE;
        if (direct_io)
            h_ = CreateFileA(path.c_str(), GENERIC_READ | GENERIC_WRITE, 0, NULL, disp,
                             FILE_ATTRIBUTE_NORMAL | FILE_FLAG_NO_BUFFERING, NULL);
        if (h_ != INVALID_HANDLE_VALUE) direct_ = true;
        else h_ = CreateFileA(path.c_str(), GENERIC_READ | GENERIC_WRITE, 0, NULL, disp, FILE_ATTRIBUTE_NORMAL, NULL);
        if (h_ == INVALID_HANDLE_VALUE)
            throw IoError("cannot open file '" + path + "' (Windows error " + itoa_((long)GetLastError()) + ")");
        if (!create) {
            LARGE_INTEGER sz;
            if (!GetFileSizeEx(h_, &sz)) throw IoError("cannot get file size of '" + path + "'");
            n_ = (uint32_t)(sz.QuadPart / page_size);
        }
#else
        (void)direct_io;  // POSIX 版本未實作 O_DIRECT
        fd_ = ::open(path.c_str(), O_RDWR | (create ? (O_CREAT | O_TRUNC) : 0), 0600);
        if (fd_ < 0) throw IoError("cannot open file '" + path + "': " + std::strerror(errno));
        if (!create) {
            off_t sz = ::lseek(fd_, 0, SEEK_END);
            if (sz < 0) throw IoError("cannot get file size of '" + path + "'");
            n_ = (uint32_t)(sz / page_size);
        }
#endif
    }

    ~FilePager() {
#ifdef _WIN32
        if (h_ != INVALID_HANDLE_VALUE) CloseHandle(h_);
#else
        if (fd_ >= 0) ::close(fd_);
#endif
        if (delete_on_close_) std::remove(path_.c_str());
    }

    void set_delete_on_close(bool v) { delete_on_close_ = v; }
    bool direct_effective() const { return direct_; }
    const std::string& path() const { return path_; }
    uint32_t num_pages() const { return n_; }
    uint32_t allocate() { return n_++; }  // 頁面在第一次寫入時才真正出現在檔案裡
    bool is_disk() const { return true; }

    void read(uint32_t id, uint8_t* buf) {
        if (id >= n_) throw IoError("FilePager: read past end");
#ifdef _WIN32
        seek(id);
        DWORD got = 0;
        if (!ReadFile(h_, buf, ps_, &got, NULL))
            throw IoError("read failed on '" + path_ + "' (Windows error " + itoa_((long)GetLastError()) + ")");
        if (got < ps_) std::memset(buf + got, 0, ps_ - got);  // 配置了但還沒寫過的頁 = 全 0
#else
        ssize_t got = ::pread(fd_, buf, ps_, (off_t)id * (off_t)ps_);
        if (got < 0) throw IoError(std::string("read failed: ") + std::strerror(errno));
        if ((size_t)got < ps_) std::memset(buf + got, 0, ps_ - (size_t)got);
#endif
        ++reads_;
    }

    void write(uint32_t id, const uint8_t* buf) {
        if (id >= n_) throw IoError("FilePager: write past end");
#ifdef _WIN32
        seek(id);
        DWORD put = 0;
        if (!WriteFile(h_, buf, ps_, &put, NULL) || put != ps_)
            throw IoError("write failed on '" + path_ + "' (disk full? Windows error " + itoa_((long)GetLastError()) + ")");
#else
        ssize_t put = ::pwrite(fd_, buf, ps_, (off_t)id * (off_t)ps_);
        if (put != (ssize_t)ps_) throw IoError(std::string("write failed (disk full?): ") + std::strerror(errno));
#endif
        ++writes_;
    }

    void flush() {
#ifdef _WIN32
        FlushFileBuffers(h_);
#else
        ::fsync(fd_);
#endif
    }

private:
    static std::string itoa_(long v) {
        char b[32];
        std::snprintf(b, sizeof(b), "%ld", v);
        return b;
    }
#ifdef _WIN32
    void seek(uint32_t id) {
        LARGE_INTEGER off;
        off.QuadPart = (LONGLONG)id * (LONGLONG)ps_;
        if (!SetFilePointerEx(h_, off, NULL, FILE_BEGIN)) throw IoError("seek failed on '" + path_ + "'");
    }
    HANDLE h_;
#else
    int fd_;
#endif
    std::string path_;
    uint32_t n_;
    bool direct_, delete_on_close_;
};

}  // namespace bed

#endif
