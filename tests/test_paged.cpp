// test_paged：磁碟版 (PagedBedTree) 的正確性測試。
//   test_paged             全部執行
//   test_paged pager|pool|tree|update|fallback   只跑某一組
// 判定標準：磁碟版的結果必須和 (1) 暴力搜尋 (2) 記憶體版 BedTree 完全相同。
// (節點數、DP 次數不要求相同：兩邊的節點容量算法不同 (磁碟版依字串實際長度填頁)，樹的形狀不一樣。)
#include <iostream>
#include <memory>
#include <random>

#include "Engine.h"

using namespace bed;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond)                                                                    \
    do {                                                                               \
        ++g_checks;                                                                    \
        if (!(cond)) { ++g_fail; std::cout << "  FAIL " << __FILE__ << ":" << __LINE__ << "  " #cond "\n"; } \
    } while (0)

static std::string rand_str(std::mt19937_64& g, int maxlen, int alpha) {
    int len = (int)(g() % (uint64_t)(maxlen + 1));
    std::string s;
    for (int i = 0; i < len; ++i) s += (char)('a' + g() % (uint64_t)alpha);
    return s;
}

static std::vector<std::string> make_data(int n, int maxlen, int alpha, uint64_t seed) {
    std::mt19937_64 g(seed);
    std::vector<std::string> d;
    for (int i = 0; i < n; ++i) d.push_back(rand_str(g, maxlen, alpha));
    return d;
}

static void test_pager() {
    std::cout << "[pager] MemoryPager / FilePager\n";
    for (int disk = 0; disk < 2; ++disk) {
        std::unique_ptr<Pager> pg;
        if (disk) {
            FilePager* fp = new FilePager("test_paged_pager.tmp", 4096, true, false);
            fp->set_delete_on_close(true);
            pg.reset(fp);
        } else pg.reset(new MemoryPager(4096));
        std::vector<uint8_t> b(4096), r(4096);
        for (int i = 0; i < 20; ++i) {
            uint32_t id = pg->allocate();
            CHECK(id == (uint32_t)i);
            for (int k = 0; k < 4096; ++k) b[k] = (uint8_t)(i * 7 + k);
            pg->write(id, b.data());
        }
        CHECK(pg->num_pages() == 20);
        for (int i = 19; i >= 0; --i) {
            pg->read(i, r.data());
            bool ok = true;
            for (int k = 0; k < 4096; ++k) ok = ok && r[k] == (uint8_t)(i * 7 + k);
            CHECK(ok);
        }
        CHECK(pg->reads() == 20 && pg->writes() == 20);
        uint32_t extra = pg->allocate();  // 配置後從未寫入：讀回來必須是全 0
        pg->read(extra, r.data());
        bool zero = true;
        for (int k = 0; k < 4096; ++k) zero = zero && r[k] == 0;
        CHECK(zero);
        bool threw = false;
        try { pg->read(9999, r.data()); } catch (const IoError&) { threw = true; }
        CHECK(threw);
    }
    // 開不起來的檔案必須丟 IoError
    bool threw = false;
    try { FilePager bad("no_such_dir_xyz/never.tmp", 4096, true, false); } catch (const IoError&) { threw = true; }
    CHECK(threw);
}

static void test_pool() {
    std::cout << "[pool] BufferPool (LRU, dirty write-back)\n";
    MemoryPager pg(4096);
    BufferPool bp(&pg, 4);
    for (int i = 0; i < 50; ++i) {
        uint32_t id;
        uint8_t* b = bp.new_page(&id);
        b[0] = (uint8_t)i;
        bp.unpin(id, true);
    }
    CHECK(bp.resident() <= 4);
    for (int i = 0; i < 50; ++i) {
        uint8_t* b = bp.pin(i);
        CHECK(b[0] == (uint8_t)i);  // 被換出的 dirty page 必須已寫回
        bp.unpin(i, false);
    }
    bp.drop_all();
    CHECK(bp.resident() == 0);
    bp.reset_counters();
    bp.pin(3); bp.unpin(3, false);
    bp.pin(3); bp.unpin(3, false);
    CHECK(pg.reads() == 1 && bp.hits() == 1 && bp.misses() == 1);
    // 被 pin 的頁不能被換出
    BufferPool small(&pg, 2);
    uint8_t* p0 = small.pin(0);
    uint8_t* p1 = small.pin(1);
    small.pin(2); small.unpin(2, false);
    CHECK(p0[0] == 0 && p1[0] == 1);
    small.unpin(0, false); small.unpin(1, false);
}

struct Case { int n, L, B, sig; size_t pool; bool disk; };

static void check_vs_brute(PagedBedTree& t, const std::vector<std::string>& data, const std::vector<char>& alive,
                           const std::vector<std::string>& qs, int maxtau, const char* tag) {
    for (size_t qi = 0; qi < qs.size(); ++qi)
        for (int tau = 0; tau <= maxtau; ++tau) {
            std::vector<uint32_t> want;
            for (size_t i = 0; i < data.size(); ++i)
                if (alive[i] && edit_distance(qs[qi], data[i]) <= tau) want.push_back((uint32_t)i);
            std::vector<uint32_t> a = t.range_query(qs[qi], tau);
            std::vector<uint32_t> b = t.scan_query(qs[qi], tau);
            if (a != want || b != want) {
                std::cout << "  mismatch " << tag << " q=" << qs[qi] << " tau=" << tau << " want=" << want.size()
                          << " index=" << a.size() << " scan=" << b.size() << "\n";
            }
            CHECK(a == want);
            CHECK(b == want);
        }
}

static void test_tree() {
    std::cout << "[tree] paged tree vs brute force and vs in-memory BedTree\n";
    std::vector<std::string> data = make_data(1500, 14, 4, 11);
    data.push_back("");
    std::vector<std::string> qs = make_data(12, 14, 4, 77);
    qs.push_back(data[5]);
    qs.push_back("");
    Case cases[] = {{2, 4, 0, 0, 0, false},  {2, 4, 0, 0, 3, true},  {2, 4, 0, 16, 5, true},
                    {2, 8, 0, 64, 4, false}, {3, 4, 6, 32, 3, true}, {2, 6, 2, 8, 0, true}};
    for (size_t ci = 0; ci < sizeof(cases) / sizeof(cases[0]); ++ci) {
        const Case& c = cases[ci];
        BedConfig cfg;
        cfg.n = c.n; cfg.L = c.L; cfg.B = c.B; cfg.sig = c.sig;
        std::string tag = "case" + itos((long long)ci);
        BedTree mem(cfg);
        mem.build(data);
        EngineOptions eo;
        eo.storage = c.disk ? "disk" : "memdisk";  // memdisk: 走同一套分頁程式碼，但 page 放記憶體
        eo.pool_pages = c.pool;
        eo.workdir = ".";
        eo.fallback = false;
        std::unique_ptr<Engine> e(new Engine(cfg, eo));
        e->build(data);
        PagedBedTree& t = *e->paged();
        std::string why;
        CHECK(t.check_invariants(&why));
        if (!why.empty()) std::cout << "  invariants: " << why << "\n";
        std::vector<char> alive(data.size(), 1);
        check_vs_brute(t, data, alive, qs, 3, tag.c_str());
        // 與記憶體版比較：查詢結果必須一樣
        for (size_t qi = 0; qi < qs.size(); ++qi) {
            QueryStats sm, sd;
            std::vector<uint32_t> rm = mem.range_query(qs[qi], 2, &sm);
            std::vector<uint32_t> rd = t.range_query(qs[qi], 2, &sd);
            CHECK(rm == rd);
            CHECK(sd.dp_calls <= sd.entries_scanned && sm.results == sd.results);
            // top-k：距離序列必須相同 (同距離的 id 取捨可能不同)
            for (int bf = 0; bf < 2; ++bf)
                for (size_t k = 1; k <= 7; k += 3) {
                    std::vector<DistId> a = mem.topk_query(qs[qi], k, nullptr, bf != 0);
                    std::vector<DistId> b = t.topk_query(qs[qi], k, nullptr, bf != 0);
                    std::vector<DistId> s = t.scan_topk(qs[qi], k);
                    CHECK(a.size() == b.size() && a.size() == s.size());
                    for (size_t i = 0; i < a.size() && i < b.size() && i < s.size(); ++i) {
                        CHECK(a[i].first == b[i].first && a[i].first == s[i].first);
                        CHECK(edit_distance(qs[qi], data[b[i].second]) == b[i].first);
                    }
                }
        }
    }
    // join：自我 join 與兩集合 join
    std::vector<std::string> small = make_data(180, 10, 3, 5), small2 = make_data(150, 10, 3, 6);
    for (int sig = 0; sig <= 16; sig += 16) {
        BedConfig cfg;
        cfg.L = 4; cfg.sig = sig;
        BedTree m1(cfg), m2(cfg);
        m1.build(small);
        m2.build(small2);
        EngineOptions eo;
        eo.storage = "disk"; eo.pool_pages = 4; eo.workdir = "."; eo.fallback = false;
        Engine e1(cfg, eo), e2(cfg, eo);
        e1.build(small);
        e2.build(small2);
        for (int tau = 0; tau <= 2; ++tau) {
            QueryStats sm, sd;
            std::vector<IdPair> want = m1.scan_join(m1, tau);
            CHECK(e1.paged()->join(*e1.paged(), tau, &sd) == want);
            CHECK(e1.paged()->scan_join(*e1.paged(), tau) == want);
            m1.join(m1, tau, &sm);
            CHECK(sm.results == sd.results);
            std::vector<IdPair> want2 = m1.scan_join(m2, tau);
            CHECK(e1.paged()->join(*e2.paged(), tau) == want2);
            CHECK(e1.paged()->scan_join(*e2.paged(), tau) == want2);
        }
    }
}

static void test_update() {
    std::cout << "[update] insert / erase on the paged tree\n";
    for (int disk = 0; disk < 2; ++disk) {
        BedConfig cfg;
        cfg.L = 4; cfg.sig = 16;
        std::vector<std::string> data = make_data(400, 12, 4, 21);
        EngineOptions eo;
        eo.storage = disk ? "disk" : "memdisk"; eo.pool_pages = 6; eo.workdir = "."; eo.fallback = false;
        Engine e(cfg, eo);
        e.build(data);
        PagedBedTree& t = *e.paged();
        std::vector<char> alive(data.size(), 1);
        std::mt19937_64 g(99);
        std::vector<std::string> extra = make_data(2500, 12, 4, 33);  // 足以造成多次 leaf / internal 分裂
        for (size_t i = 0; i < extra.size(); ++i) {
            uint32_t id = t.insert(extra[i]);
            CHECK(id == data.size());
            data.push_back(extra[i]);
            alive.push_back(1);
            if (i % 5 == 0) {
                uint32_t victim = (uint32_t)(g() % data.size());
                bool had = alive[victim] != 0;
                CHECK(t.erase(victim) == had);
                alive[victim] = 0;
            }
        }
        std::string why;
        CHECK(t.check_invariants(&why));
        if (!why.empty()) std::cout << "  invariants: " << why << "\n";
        std::vector<std::string> qs = make_data(8, 12, 4, 55);
        qs.push_back(data[7]);
        check_vs_brute(t, data, alive, qs, 2, "update");
        t.drop_cache();  // 清空快取後必須從磁碟讀回同樣的內容
        check_vs_brute(t, data, alive, qs, 2, "update-cold");
        size_t live = 0;
        for (size_t i = 0; i < alive.size(); ++i) live += alive[i] ? 1 : 0;
        CHECK(t.size() == live);
        CHECK(t.str(7) == data[7]);
    }
}

static void test_fallback() {
    std::cout << "[fallback] disk failure -> in-memory BedTree\n";
    std::vector<std::string> data = make_data(300, 10, 4, 3);
    BedConfig cfg;
    cfg.L = 4; cfg.sig = 8;
    // 1. 工作目錄不存在：必須退回記憶體版，且查詢結果正確
    {
        EngineOptions eo;
        eo.storage = "disk"; eo.workdir = "no_such_dir_xyz/sub"; eo.fallback = true;
        Engine e(cfg, eo);
        e.build(data);
        CHECK(e.fell_back());
        CHECK(!e.is_disk());
        CHECK(!e.fallback_reason().empty());
        std::vector<uint32_t> want;
        for (size_t i = 0; i < data.size(); ++i) if (edit_distance(data[3], data[i]) <= 2) want.push_back((uint32_t)i);
        CHECK(e.range_query(data[3], 2) == want);
        CHECK(e.scan_query(data[3], 2) == want);
    }
    // 2. 同樣情況但不允許退回：必須丟 IoError
    {
        EngineOptions eo;
        eo.storage = "disk"; eo.workdir = "no_such_dir_xyz/sub"; eo.fallback = false;
        bool threw = false;
        try { Engine e(cfg, eo); e.build(data); } catch (const IoError&) { threw = true; }
        CHECK(threw);
    }
    // 3. 單一字串比一頁還長：磁碟版放不下，退回記憶體版
    {
        std::vector<std::string> big = data;
        big.push_back(std::string(5000, 'x'));
        EngineOptions eo;
        eo.storage = "disk"; eo.workdir = "."; eo.fallback = true;
        Engine e(cfg, eo);
        e.build(big);
        CHECK(e.fell_back());
        CHECK(e.range_query(std::string(5000, 'x'), 0).size() == 1);
    }
    // 4. storage=mem：永遠是記憶體版
    {
        EngineOptions eo;
        eo.storage = "mem";
        Engine e(cfg, eo);
        e.build(data);
        CHECK(!e.is_disk() && !e.fell_back());
    }
}

int main(int argc, char** argv) {
    std::string which = argc > 1 ? argv[1] : "all";
    bool all = which == "all";
    if (all || which == "pager") test_pager();
    if (all || which == "pool") test_pool();
    if (all || which == "tree") test_tree();
    if (all || which == "update") test_update();
    if (all || which == "fallback") test_fallback();
    std::cout << g_checks << " checks, " << g_fail << " failures\n";
    return g_fail == 0 ? 0 : 1;
}
