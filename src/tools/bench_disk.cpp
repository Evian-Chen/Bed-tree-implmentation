// bench_disk：磁碟版實驗。主要指標是「實際從檔案讀進來的 page 數」(physical page reads)，時間是次要指標。
//   bench_disk d1 --data F    範圍查詢：scan vs Bed-tree vs Bed+-tree，三種 buffer pool 大小，cold / warm cache
//   bench_disk d2 --data F    更新：插入 / 刪除的 page 讀寫次數 (含寫回)
//   bench_disk d3 --data F    top-k 查詢
//   bench_disk d4 --data F    all-pairs join (--join-sizes 5000,10000)
//   bench_disk d5 --data F    signature 維度 S 的影響 (--sigs 16,32,64)
//   bench_disk all --data F   d1 ~ d5
// 選項： --limit N  --qcount 100  --taus 1,2,3  --page 4096  --pool-mb 1,8,64  --L 4  --sig 64
//        --storage disk|memdisk  --workdir DIR (預設系統暫存目錄)  --direct (繞過 OS 檔案快取)  --out results
// 注意：每個方法的查詢結果都會和 scan 比對，不一致會顯示 MISMATCH。
// 如果磁碟版建不起來 (退回記憶體版)，該實驗會被跳過並印出原因，不會把記憶體的數字當成磁碟的。
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <random>

#include "Cli.h"
#include "Engine.h"

using namespace bed;

static std::string g_out = "results";
static int g_mismatch = 0;
static int g_page = 4096;
static std::string g_storage = "disk", g_workdir;
static bool g_direct = false;
static int g_L = 4, g_sig = 64;

static std::string mutate(const std::string& s, int edits, std::mt19937_64& g) {
    std::string t = s;
    for (int e = 0; e < edits; ++e) {
        int op = (int)(g() % 3);
        char c = (char)('a' + g() % 26);
        if (t.empty()) op = 0;
        if (op == 0) t.insert(t.begin() + (long)(g() % (t.size() + 1)), c);
        else if (op == 1) t.erase(t.begin() + (long)(g() % t.size()));
        else t[g() % t.size()] = c;
    }
    return t;
}

static std::vector<std::string> make_queries(const std::vector<std::string>& data, int count, int edits, uint64_t seed) {
    std::mt19937_64 g(seed + (uint64_t)edits * 1000003ULL);
    std::vector<std::string> q;
    for (int i = 0; i < count; ++i) q.push_back(mutate(data[g() % data.size()], edits, g));
    return q;
}

static std::unique_ptr<Engine> make_engine(const std::vector<std::string>& data, int sig, size_t pool_pages) {
    BedConfig cfg;
    cfg.n = 2; cfg.L = g_L; cfg.sig = sig; cfg.page_bytes = (size_t)g_page;
    EngineOptions eo;
    eo.storage = g_storage; eo.workdir = g_workdir; eo.pool_pages = pool_pages; eo.direct_io = g_direct;
    eo.fallback = true; eo.keep_copy = true;
    std::unique_ptr<Engine> e(new Engine(cfg, eo));
    Timer t;
    e->build(data);
    if (e->fell_back()) {
        std::cout << "  !! disk storage unavailable (" << e->fallback_reason() << ") -> experiment skipped\n";
        return std::unique_ptr<Engine>();
    }
    std::cout << "  built sig=" << sig << " pool=" << pool_pages << " pages in " << std::fixed << std::setprecision(2)
              << t.seconds() << "s";
    EngineStorage s = e->storage();
    std::cout << "  tree_pages=" << s.tree_pages << " heap_pages=" << s.heap_pages << " height=" << s.height
              << (g_direct ? (e->direct_effective() ? " direct-io=on" : " direct-io=REQUESTED-BUT-NOT-AVAILABLE") : "")
              << "\n";
    return e;
}

struct M {
    double reads = 0, hits = 0, us = 0, dp = 0, nodes = 0, results = 0;
};

static std::string f1(double v, int p = 1) {
    std::ostringstream o;
    o << std::fixed << std::setprecision(p) << v;
    return o.str();
}

// 對每個 query 呼叫 fn(q, stats) -> 結果向量；cold: 每個 query 前清空快取；warm: 先跑一輪暖機
template <class R, class F>
static M measure(Engine& e, const std::vector<std::string>& qs, bool cold, F fn, std::vector<R>* keep) {
    if (!cold) for (size_t i = 0; i < qs.size(); ++i) { QueryStats s; fn(qs[i], &s); }
    M m;
    for (size_t i = 0; i < qs.size(); ++i) {
        if (cold) e.drop_cache();
        e.reset_io();
        QueryStats s;
        Timer t;
        R r = fn(qs[i], &s);
        double us = t.seconds() * 1e6;
        IoStats io = e.io();
        m.reads += (double)io.reads();
        m.hits += (double)io.hits;
        m.us += us;
        m.dp += (double)s.dp_calls;
        m.nodes += (double)s.nodes();
        m.results += (double)s.results;
        if (keep) keep->push_back(r);
    }
    double n = (double)qs.size();
    m.reads /= n; m.hits /= n; m.us /= n; m.dp /= n; m.nodes /= n; m.results /= n;
    return m;
}

static void csv_header(std::ofstream& f, const std::string& cols) { f << cols << "\n"; }

// ---------------------------------------------------------------------------------------------
static void d1(const std::vector<std::string>& data, const std::vector<int>& taus, int qcount,
               const std::vector<int>& pool_mb, uint64_t seed) {
    std::cout << "\n=== D1: range query, physical page reads ===\n";
    std::ofstream f((g_out + "/d1_range.csv").c_str());
    csv_header(f, "pool_mb,cache,tau,method,phys_reads,hits,dp_calls,nodes,us_per_query,results,tree_pages,heap_pages,mismatch");
    for (size_t pi = 0; pi < pool_mb.size(); ++pi) {
        size_t pool = (size_t)pool_mb[pi] * 1024 * 1024 / (size_t)g_page;
        std::cout << "-- pool " << pool_mb[pi] << " MB (" << pool << " pages)\n";
        std::unique_ptr<Engine> bed = make_engine(data, 0, pool);
        std::unique_ptr<Engine> bedp = make_engine(data, g_sig, pool);
        if (!bed || !bedp) return;
        for (int cold = 1; cold >= 0; --cold) {
            for (size_t ti = 0; ti < taus.size(); ++ti) {
                int tau = taus[ti];
                std::vector<std::string> qs = make_queries(data, qcount, 2, seed);
                typedef std::vector<uint32_t> R;
                std::vector<R> ref, r1, r2;
                M ms = measure<R>(*bed, qs, cold != 0, [&](const std::string& q, QueryStats* s) { return bed->scan_query(q, tau, s); }, &ref);
                M m1 = measure<R>(*bed, qs, cold != 0, [&](const std::string& q, QueryStats* s) { return bed->range_query(q, tau, s); }, &r1);
                M m2 = measure<R>(*bedp, qs, cold != 0, [&](const std::string& q, QueryStats* s) { return bedp->range_query(q, tau, s); }, &r2);
                int mis1 = r1 == ref ? 0 : 1, mis2 = r2 == ref ? 0 : 1;
                g_mismatch += mis1 + mis2;
                struct Line { const char* name; const M* m; Engine* e; int mis; };
                Line lines[3] = {{"scan", &ms, bed.get(), 0}, {"Bed-tree", &m1, bed.get(), mis1}, {"Bed+-tree", &m2, bedp.get(), mis2}};
                for (int k = 0; k < 3; ++k) {
                    EngineStorage s = lines[k].e->storage();
                    std::cout << "  " << (cold ? "cold" : "warm") << " tau=" << tau << " " << std::left << std::setw(10) << lines[k].name
                              << std::right << " reads/q=" << std::setw(9) << f1(lines[k].m->reads) << " hits/q=" << std::setw(9)
                              << f1(lines[k].m->hits, 0) << " dp/q=" << std::setw(8) << f1(lines[k].m->dp, 0) << " us/q="
                              << std::setw(9) << f1(lines[k].m->us, 0) << " results/q=" << f1(lines[k].m->results)
                              << (lines[k].mis ? "  MISMATCH" : "") << "\n";
                    f << pool_mb[pi] << "," << (cold ? "cold" : "warm") << "," << tau << "," << lines[k].name << ","
                      << lines[k].m->reads << "," << lines[k].m->hits << "," << lines[k].m->dp << "," << lines[k].m->nodes << ","
                      << lines[k].m->us << "," << lines[k].m->results << "," << s.tree_pages << "," << s.heap_pages << ","
                      << lines[k].mis << "\n";
                }
            }
        }
    }
    std::cout << "  -> " << g_out << "/d1_range.csv\n";
}

// ---------------------------------------------------------------------------------------------
static void d2(const std::vector<std::string>& data, int pool_mb, uint64_t seed) {
    std::cout << "\n=== D2: updates (insert / erase), physical page reads and writes ===\n";
    std::ofstream f((g_out + "/d2_update.csv").c_str());
    csv_header(f, "method,op,count,phys_reads_per_op,phys_writes_per_op,us_per_op,final_tree_pages,mismatch");
    size_t pool = (size_t)pool_mb * 1024 * 1024 / (size_t)g_page;
    size_t n0 = data.size() * 8 / 10;
    std::vector<std::string> base(data.begin(), data.begin() + (long)n0);
    size_t nins = std::min<size_t>(data.size() - n0, 5000), ners = 2000;
    for (int sig = 0; sig <= g_sig; sig += g_sig ? g_sig : 1) {
        std::cout << "-- " << (sig ? "Bed+-tree" : "Bed-tree") << " pool " << pool_mb << " MB\n";
        std::unique_ptr<Engine> e = make_engine(base, sig, pool);
        if (!e) return;
        std::vector<std::string> cur = base;
        std::vector<char> alive(base.size(), 1);
        e->drop_cache();
        e->reset_io();
        Timer t;
        for (size_t i = 0; i < nins; ++i) { e->insert(data[n0 + i]); cur.push_back(data[n0 + i]); alive.push_back(1); }
        e->drop_cache();  // 把 dirty page 寫回，寫入次數才完整
        double sec = t.seconds();
        IoStats io = e->io();
        std::cout << "  insert x" << nins << ": reads/op=" << f1((double)io.reads() / (double)nins, 2) << " writes/op="
                  << f1((double)io.writes / (double)nins, 2) << " us/op=" << f1(sec * 1e6 / (double)nins, 1) << "\n";
        std::ostringstream ins_line;
        ins_line << (sig ? "Bed+-tree" : "Bed-tree") << ",insert," << nins << "," << (double)io.reads() / (double)nins << ","
                 << (double)io.writes / (double)nins << "," << sec * 1e6 / (double)nins;
        std::mt19937_64 g(seed + 5);
        e->drop_cache();
        e->reset_io();
        Timer t2;
        size_t done = 0;
        for (size_t i = 0; i < ners; ++i) {
            uint32_t id = (uint32_t)(g() % cur.size());
            if (e->erase(id)) { alive[id] = 0; ++done; }
        }
        e->drop_cache();
        double sec2 = t2.seconds();
        IoStats io2 = e->io();
        double dn = (double)std::max<size_t>(done, 1);
        std::cout << "  erase  x" << done << ": reads/op=" << f1((double)io2.reads() / dn, 2) << " writes/op="
                  << f1((double)io2.writes / dn, 2) << " us/op=" << f1(sec2 * 1e6 / dn, 1) << "\n";
        // 更新後查詢必須仍然正確
        int mis = 0;
        std::vector<std::string> qs = make_queries(cur, 30, 2, seed);
        for (size_t i = 0; i < qs.size(); ++i) {
            std::vector<uint32_t> want;
            for (size_t j = 0; j < cur.size(); ++j)
                if (alive[j] && std::abs((int)cur[j].size() - (int)qs[i].size()) <= 2 && verify_ed(qs[i], cur[j], 2) <= 2)
                    want.push_back((uint32_t)j);
            if (e->range_query(qs[i], 2) != want) ++mis;
        }
        g_mismatch += mis;
        EngineStorage s = e->storage();
        std::cout << "  after updates: tree_pages=" << s.tree_pages << "  query check mismatches=" << mis << "\n";
        f << ins_line.str() << "," << s.tree_pages << "," << mis << "\n";
        f << (sig ? "Bed+-tree" : "Bed-tree") << ",erase," << done << "," << (double)io2.reads() / dn << ","
          << (double)io2.writes / dn << "," << sec2 * 1e6 / dn << "," << s.tree_pages << "," << mis << "\n";
        if (sig == g_sig) break;
    }
    std::cout << "  -> " << g_out << "/d2_update.csv\n";
}

// ---------------------------------------------------------------------------------------------
static bool same_dists(const std::vector<std::vector<DistId> >& a, const std::vector<std::vector<DistId> >& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].size() != b[i].size()) return false;
        for (size_t j = 0; j < a[i].size(); ++j) if (a[i][j].first != b[i][j].first) return false;
    }
    return true;
}

static void d3(const std::vector<std::string>& data, int qcount, int pool_mb, uint64_t seed) {
    std::cout << "\n=== D3: top-k, physical page reads (cold cache per query) ===\n";
    std::ofstream f((g_out + "/d3_topk.csv").c_str());
    csv_header(f, "k,method,phys_reads,dp_calls,nodes,us_per_query,mismatch");
    size_t pool = (size_t)pool_mb * 1024 * 1024 / (size_t)g_page;
    std::unique_ptr<Engine> bed = make_engine(data, 0, pool);
    std::unique_ptr<Engine> bedp = make_engine(data, g_sig, pool);
    if (!bed || !bedp) return;
    std::vector<std::string> qs = make_queries(data, qcount, 2, seed);
    int ks[] = {1, 10, 100};
    typedef std::vector<DistId> R;
    for (int ki = 0; ki < 3; ++ki) {
        size_t k = (size_t)ks[ki];
        std::vector<R> ref, a, b, c;
        M ms = measure<R>(*bed, qs, true, [&](const std::string& q, QueryStats* s) { return bed->scan_topk(q, k, s); }, &ref);
        M m1 = measure<R>(*bed, qs, true, [&](const std::string& q, QueryStats* s) { return bed->topk_query(q, k, s, true); }, &a);
        M m2 = measure<R>(*bedp, qs, true, [&](const std::string& q, QueryStats* s) { return bedp->topk_query(q, k, s, true); }, &b);
        M m3 = measure<R>(*bedp, qs, true, [&](const std::string& q, QueryStats* s) { return bedp->topk_query(q, k, s, false); }, &c);
        int mis[4] = {0, same_dists(ref, a) ? 0 : 1, same_dists(ref, b) ? 0 : 1, same_dists(ref, c) ? 0 : 1};
        g_mismatch += mis[1] + mis[2] + mis[3];
        const char* names[4] = {"scan", "Bed best-first", "Bed+ best-first", "Bed+ paper-order"};
        const M* ms4[4] = {&ms, &m1, &m2, &m3};
        for (int i = 0; i < 4; ++i) {
            std::cout << "  k=" << std::setw(3) << k << " " << std::left << std::setw(17) << names[i] << std::right
                      << " reads/q=" << std::setw(9) << f1(ms4[i]->reads) << " dp/q=" << std::setw(9) << f1(ms4[i]->dp, 0)
                      << " us/q=" << std::setw(9) << f1(ms4[i]->us, 0) << (mis[i] ? "  MISMATCH" : "") << "\n";
            f << k << "," << names[i] << "," << ms4[i]->reads << "," << ms4[i]->dp << "," << ms4[i]->nodes << "," << ms4[i]->us
              << "," << mis[i] << "\n";
        }
    }
    std::cout << "  -> " << g_out << "/d3_topk.csv\n";
}

// ---------------------------------------------------------------------------------------------
static void d4(const std::vector<std::string>& data, const std::vector<int>& sizes, int pool_mb) {
    std::cout << "\n=== D4: all-pairs self join, physical page reads (cold cache) ===\n";
    std::ofstream f((g_out + "/d4_join.csv").c_str());
    csv_header(f, "n,tau,method,phys_reads,dp_calls,node_pairs,seconds,results,mismatch");
    size_t pool = (size_t)pool_mb * 1024 * 1024 / (size_t)g_page;
    for (size_t si = 0; si < sizes.size(); ++si) {
        size_t n = std::min<size_t>((size_t)sizes[si], data.size());
        std::vector<std::string> sub(data.begin(), data.begin() + (long)n);
        std::cout << "-- n=" << n << "\n";
        std::unique_ptr<Engine> bed = make_engine(sub, 0, pool);
        std::unique_ptr<Engine> bedp = make_engine(sub, g_sig, pool);
        if (!bed || !bedp) return;
        for (int tau = 1; tau <= 2; ++tau) {
            struct Run { const char* name; Engine* e; int mode; };
            Run runs[3] = {{"scan", bed.get(), 0}, {"Bed-tree", bed.get(), 1}, {"Bed+-tree", bedp.get(), 1}};
            std::vector<IdPair> ref;
            for (int r = 0; r < 3; ++r) {
                runs[r].e->drop_cache();
                runs[r].e->reset_io();
                QueryStats s;
                Timer t;
                std::vector<IdPair> res = runs[r].mode == 0 ? runs[r].e->scan_join(*runs[r].e, tau, &s)
                                                            : runs[r].e->join(*runs[r].e, tau, &s);
                double sec = t.seconds();
                IoStats io = runs[r].e->io();
                int mis = 0;
                if (r == 0) ref = res; else if (res != ref) mis = 1;
                g_mismatch += mis;
                std::cout << "  tau=" << tau << " " << std::left << std::setw(10) << runs[r].name << std::right
                          << " reads=" << std::setw(10) << io.reads() << " dp=" << std::setw(12) << s.dp_calls << " node-pairs="
                          << std::setw(9) << s.nodes() << " time=" << std::setw(8) << f1(sec, 2) << "s results=" << res.size()
                          << (mis ? "  MISMATCH" : "") << "\n";
                f << n << "," << tau << "," << runs[r].name << "," << io.reads() << "," << s.dp_calls << "," << s.nodes() << ","
                  << sec << "," << res.size() << "," << mis << "\n";
            }
        }
    }
    std::cout << "  -> " << g_out << "/d4_join.csv\n";
}

// ---------------------------------------------------------------------------------------------
// D5：signature 維度 S 的影響 (範圍查詢，cold cache)。S=0 是 Bed-tree。
static void d5(const std::vector<std::string>& data, const std::vector<int>& taus, int qcount, int pool_mb,
               const std::vector<int>& sigs, uint64_t seed) {
    std::cout << "\n=== D5: signature size S (range query, cold cache) ===\n";
    std::ofstream f((g_out + "/d5_sig.csv").c_str());
    csv_header(f, "S,tau,phys_reads,dp_calls,us_per_query,tree_pages,mismatch");
    size_t pool = (size_t)pool_mb * 1024 * 1024 / (size_t)g_page;
    std::vector<int> all;
    all.push_back(0);
    for (size_t i = 0; i < sigs.size(); ++i) all.push_back(sigs[i]);
    std::vector<std::unique_ptr<Engine> > engs;
    for (size_t i = 0; i < all.size(); ++i) {
        engs.push_back(make_engine(data, all[i], pool));
        if (!engs.back()) return;
    }
    typedef std::vector<uint32_t> R;
    for (size_t ti = 0; ti < taus.size(); ++ti) {
        int tau = taus[ti];
        std::vector<std::string> qs = make_queries(data, qcount, 2, seed);
        std::vector<R> ref;
        measure<R>(*engs[0], qs, true, [&](const std::string& q, QueryStats* s) { return engs[0]->scan_query(q, tau, s); }, &ref);
        for (size_t i = 0; i < all.size(); ++i) {
            std::vector<R> got;
            Engine& e = *engs[i];
            M m = measure<R>(e, qs, true, [&](const std::string& q, QueryStats* s) { return e.range_query(q, tau, s); }, &got);
            int mis = got == ref ? 0 : 1;
            g_mismatch += mis;
            std::cout << "  tau=" << tau << " S=" << std::setw(2) << all[i] << " reads/q=" << std::setw(9) << f1(m.reads)
                      << " dp/q=" << std::setw(9) << f1(m.dp, 0) << " us/q=" << std::setw(9) << f1(m.us, 0)
                      << " pages=" << e.storage().tree_pages << (mis ? "  MISMATCH" : "") << "\n";
            f << all[i] << "," << tau << "," << m.reads << "," << m.dp << "," << m.us << "," << e.storage().tree_pages << ","
              << mis << "\n";
        }
    }
    std::cout << "  -> " << g_out << "/d5_sig.csv\n";
}

int main(int argc, char** argv) {
    Args a(argc, argv);
    if (a.pos.empty() || !a.has("data")) {
        std::cerr << "usage: bench_disk d1|d2|d3|d4|all --data FILE [--limit N] [--qcount 100] [--taus 1,2,3] [--pool-mb 1,8,64]\n"
                     "                  [--page 4096] [--L 4] [--sig 64] [--storage disk|memdisk] [--workdir DIR] [--direct] [--out results]\n";
        return 1;
    }
    std::vector<std::string> data = load_lines(a.get("data"));
    int limit = a.geti("limit", 0);
    if (limit > 0 && (size_t)limit < data.size()) data.resize((size_t)limit);
    g_out = a.get("out", "results");
    g_page = a.geti("page", 4096);
    g_storage = a.get("storage", "disk");
    g_workdir = a.get("workdir", "");
    g_direct = a.has("direct");
    g_L = a.geti("L", 4);
    g_sig = a.geti("sig", 64);
    int qcount = a.geti("qcount", 100);
    uint64_t seed = (uint64_t)a.geti("seed", 7);
    std::vector<int> taus = parse_int_list(a.get("taus", "1,2,3"));
    std::vector<int> pools = parse_int_list(a.get("pool-mb", "1,8,64"));
    std::vector<int> jsz = parse_int_list(a.get("join-sizes", "5000,10000"));
    int mid_pool = pools.size() > 1 ? pools[1] : pools[0];
    std::cout << "data: " << a.get("data") << "  strings=" << data.size() << "  page=" << g_page << "B  storage=" << g_storage
              << "  L=" << g_L << "  S=" << g_sig << "\n";
    std::string w = a.pos[0];
    try {
        if (w == "d1" || w == "all") d1(data, taus, qcount, pools, seed);
        if (w == "d2" || w == "all") d2(data, mid_pool, seed);
        if (w == "d3" || w == "all") d3(data, qcount, mid_pool, seed);
        if (w == "d4" || w == "all") d4(data, jsz, mid_pool);
        if (w == "d5" || w == "all") d5(data, taus, qcount, mid_pool, parse_int_list(a.get("sigs", "16,32,64")), seed);
    } catch (const IoError& e) {
        std::cerr << "I/O error: " << e.what() << "\n";
        return 3;
    }
    std::cout << "\nTOTAL MISMATCHES: " << g_mismatch << (g_mismatch ? "  <-- BUG\n" : "  (all methods agree)\n");
    return g_mismatch ? 1 : 0;
}
