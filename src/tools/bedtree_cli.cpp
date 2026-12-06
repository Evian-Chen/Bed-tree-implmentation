// bedtree_cli：建索引並執行範圍查詢 (ED <= tau)
//   bedtree_cli --data data/sample_words.txt --q "recieve" --tau 2
//   bedtree_cli --data F --q "recieve" --tau 2 --mode bedplus --L 4 --sig 64
//   bedtree_cli --data F --queries data/sample_queries.txt --tau 1 --compare
// 選項：
//   --mode scan|bed|bedplus   (預設 --compare 同時跑三種；單獨指定時只跑一種)
//   --n 2   gram 長度         --L 4   排序用 bucket 數 (低維)
//   --sig 64  Bed+ 的 signature 維度 (--mode bedplus 預設 64)
//   --page 4096  page 大小            --show 10  最多列出幾筆結果
//   --storage mem|disk   mem (預設)：記憶體版；disk：磁碟版 (page file + buffer pool)，
//                        失敗時自動退回記憶體版並印出原因 (加 --no-fallback 則改成直接報錯)
//   --pool-mb 8   磁碟版 buffer pool 大小 (MB，0 = 不限)     --workdir DIR  索引暫存檔位置
//   --direct      磁碟版繞過作業系統檔案快取 (讓 I/O 次數與時間更接近真實磁碟)
#include <iomanip>
#include <iostream>

#include "Cli.h"
#include "Engine.h"

using namespace bed;

static EngineOptions engine_opts(const Args& a, const BedConfig& b) {
    EngineOptions eo;
    eo.storage = a.get("storage", "mem");
    eo.workdir = a.get("workdir", "");
    eo.pool_pages = (size_t)a.geti("pool-mb", 8) * 1024 * 1024 / b.page_bytes;
    eo.direct_io = a.has("direct");
    eo.fallback = !a.has("no-fallback");
    return eo;
}

static void note_engine(const Engine& e) {
    if (e.fell_back()) std::cout << "  [!] disk storage failed, using the in-memory tree: " << e.fallback_reason() << "\n";
}

struct Run {
    std::string name;
    BedConfig cfg;
    bool scan;
};

static void print_stats(const std::string& name, const QueryStats& s, size_t nq, double sec) {
    std::cout << "  " << std::left << std::setw(8) << name << std::right
              << " time/query=" << std::fixed << std::setprecision(1) << (sec / nq * 1e6) << "us"
              << "  nodes=" << (double)s.nodes() / nq << " (internal " << (double)s.internal_visited / nq
              << ", leaf " << (double)s.leaf_visited / nq << ")"
              << "  entries_scanned=" << (double)s.entries_scanned / nq
              << "  pruned_key=" << (double)s.pruned_by_key / nq
              << "  pruned_sig=" << (double)s.pruned_by_sig / nq
              << "  len_skip=" << (double)s.len_skipped / nq
              << "  DP=" << (double)s.dp_calls / nq
              << "  results=" << (double)s.results / nq << "\n";
}

// ---- top-k 與 join (--op topk / --op join) ----
static std::vector<int> dists_of(const std::vector<DistId>& v) {
    std::vector<int> d;
    for (size_t i = 0; i < v.size(); ++i) d.push_back(v[i].first);
    return d;
}

static int run_topk(const Args& a, const std::vector<std::string>& data, const std::vector<std::string>& queries,
                    const BedConfig& base) {
    size_t k = (size_t)a.geti("k", 5);
    bool best_first = a.has("best-first");
    BedConfig c0 = base; c0.sig = 0;
    BedConfig c1 = base; c1.sig = a.geti("sig", 64);
    std::string mode = a.get("mode", "all");
    struct R { std::string name; BedConfig cfg; bool scan; };
    std::vector<R> runs;
    if (mode == "scan" || mode == "all") runs.push_back({"scan", c0, true});
    if (mode == "bed" || mode == "all") runs.push_back({"bed", c0, false});
    if (mode == "bedplus" || mode == "all") runs.push_back({"bed+", c1, false});
    std::cout << "TOP-K  data=" << data.size() << "  queries=" << queries.size() << "  k=" << k
              << "  traversal=" << (best_first ? "best-first" : "paper (key order)") << "\n";
    std::vector<std::vector<int> > ref;
    bool bad = false;
    for (size_t r = 0; r < runs.size(); ++r) {
        Engine t(runs[r].cfg, engine_opts(a, runs[r].cfg));
        t.build(data);
        note_engine(t);
        QueryStats total;
        std::vector<std::vector<int> > got;
        std::vector<DistId> last;
        Timer tm;
        for (size_t i = 0; i < queries.size(); ++i) {
            last = runs[r].scan ? t.scan_topk(queries[i], k, &total) : t.topk_query(queries[i], k, &total, best_first);
            got.push_back(dists_of(last));
        }
        double sec = tm.seconds();
        print_stats(runs[r].name, total, queries.size(), sec);
        if (t.is_disk()) std::cout << "           disk: physical page reads=" << t.io().reads() << " (buffer hits " << t.io().hits << ")\n";
        if (r == 0) ref = got; else if (got != ref) { bad = true; std::cout << "  !! distances differ from first run\n"; }
        if (queries.size() == 1 && r + 1 == runs.size()) {
            std::cout << "\ntop-" << k << " for \"" << queries[0] << "\":\n";
            for (size_t i = 0; i < last.size(); ++i)
                std::cout << "  " << t.str(last[i].second) << "   (ed=" << last[i].first << ")\n";
        }
    }
    if (runs.size() > 1) std::cout << "\ndistance lists identical across modes: " << (bad ? "NO" : "yes") << "\n";
    return bad ? 1 : 0;
}

static int run_join(const Args& a, const std::vector<std::string>& data, const BedConfig& base) {
    int tau = a.geti("tau", 1);
    bool two = a.has("data2");
    std::vector<std::string> data2;
    if (two) data2 = load_lines(a.get("data2"));
    BedConfig c0 = base; c0.sig = 0;
    BedConfig c1 = base; c1.sig = a.geti("sig", 64);
    std::string mode = a.get("mode", "all");
    struct R { std::string name; BedConfig cfg; bool scan; };
    std::vector<R> runs;
    if (mode == "scan" || mode == "all") runs.push_back({"scan", c0, true});
    if (mode == "bed" || mode == "all") runs.push_back({"bed", c0, false});
    if (mode == "bedplus" || mode == "all") runs.push_back({"bed+", c1, false});
    std::cout << "JOIN (" << (two ? "two sets" : "self join") << ")  |D1|=" << data.size();
    if (two) std::cout << " |D2|=" << data2.size();
    std::cout << "  tau=" << tau << "\n";
    std::vector<IdPair> ref;
    bool bad = false, have_ref = false;
    for (size_t r = 0; r < runs.size(); ++r) {
        Engine t1(runs[r].cfg, engine_opts(a, runs[r].cfg)), t2(runs[r].cfg, engine_opts(a, runs[r].cfg));
        t1.build(data);
        if (two) t2.build(data2);
        note_engine(t1);
        Engine& other = two ? t2 : t1;
        QueryStats st;
        Timer tm;
        std::vector<IdPair> res = runs[r].scan ? t1.scan_join(other, tau, &st) : t1.join(other, tau, &st);
        double sec = tm.seconds();
        std::cout << "  " << std::left << std::setw(8) << runs[r].name << std::right << " time=" << std::fixed
                  << std::setprecision(1) << sec * 1000 << "ms  node_pairs(int/leaf)=" << st.internal_visited << "/"
                  << st.leaf_visited << "  pruned_node_pairs=" << st.children_pruned
                  << "  entry_pairs=" << st.entries_scanned << "  pruned_key=" << st.pruned_by_key
                  << "  pruned_sig=" << st.pruned_by_sig << "  len_skip=" << st.len_skipped << "  DP=" << st.dp_calls
                  << "  pairs=" << res.size() << "\n";
        if (t1.is_disk()) std::cout << "           disk: physical page reads=" << t1.io().reads() + (two ? t2.io().reads() : 0) << "\n";
        if (!have_ref) { ref = res; have_ref = true; } else if (res != ref) { bad = true; std::cout << "  !! pairs differ from first run\n"; }
        if (r + 1 == runs.size()) {
            int show = a.geti("show", 10);
            std::cout << "\nfirst pairs:\n";
            for (size_t i = 0; i < res.size() && (int)i < show; ++i)
                std::cout << "  \"" << t1.str(res[i].first) << "\"  ~  \"" << other.str(res[i].second) << "\"\n";
        }
    }
    if (runs.size() > 1) std::cout << "\npair sets identical across modes: " << (bad ? "NO" : "yes") << "\n";
    return bad ? 1 : 0;
}

static int real_main(int argc, char** argv) {
    Args a(argc, argv);
    const std::string op = a.get("op", "range");
    if (!a.has("data") || (op != "join" && !a.has("q") && !a.has("queries"))) {
        std::cerr << "usage:\n"
                  << "  bedtree_cli --data F (--q STR | --queries F) --tau T [--mode scan|bed|bedplus] [--compare]\n"
                  << "  bedtree_cli --op topk --data F (--q STR | --queries F) --k K [--best-first]\n"
                  << "  bedtree_cli --op join --data F [--data2 F2] --tau T\n";
        return 2;
    }
    if (op == "topk" || op == "join") {
        std::vector<std::string> d = load_lines(a.get("data"));
        BedConfig b;
        b.n = a.geti("n", 2);
        b.L = a.geti("L", 4);
        b.page_bytes = (size_t)a.geti("page", 4096);
        if (op == "join") return run_join(a, d, b);
        std::vector<std::string> qs;
        if (a.has("q")) qs.push_back(a.get("q")); else qs = load_lines(a.get("queries"));
        return run_topk(a, d, qs, b);
    }
    std::vector<std::string> data = load_lines(a.get("data"));
    std::vector<std::string> queries;
    if (a.has("q")) queries.push_back(a.get("q"));
    else queries = load_lines(a.get("queries"));
    int tau = a.geti("tau", 1);
    int show = a.geti("show", 10);

    BedConfig base;
    base.n = a.geti("n", 2);
    base.L = a.geti("L", 4);
    base.page_bytes = (size_t)a.geti("page", 4096);

    std::vector<Run> runs;
    std::string mode = a.get("mode", a.has("compare") ? "all" : "bedplus");
    BedConfig c0 = base; c0.sig = 0;
    BedConfig c1 = base; c1.sig = a.geti("sig", 64);
    if (mode == "scan" || mode == "all") runs.push_back({"scan", c0, true});
    if (mode == "bed" || mode == "all") runs.push_back({"bed", c0, false});
    if (mode == "bedplus" || mode == "all") runs.push_back({"bed+", c1, false});
    if (runs.empty()) { std::cerr << "bad --mode\n"; return 2; }

    std::cout << "data=" << data.size() << " strings, queries=" << queries.size() << ", tau=" << tau
              << ", n=" << base.n << ", L=" << base.L << ", page=" << base.page_bytes << "B\n";

    std::vector<std::vector<uint32_t> > reference;  // 第一個 run 的結果，用來互相比對
    bool mismatch = false;
    for (size_t r = 0; r < runs.size(); ++r) {
        Engine t(runs[r].cfg, engine_opts(a, runs[r].cfg));
        Timer tb;
        t.build(data);
        double build_s = tb.seconds();
        note_engine(t);
        QueryStats total;
        Timer tq;
        std::vector<std::vector<uint32_t> > res;
        for (size_t i = 0; i < queries.size(); ++i)
            res.push_back(runs[r].scan ? t.scan_query(queries[i], tau, &total)
                                       : t.range_query(queries[i], tau, &total));
        double q_s = tq.seconds();
        EngineStorage si = t.storage();
        std::cout << "\n[" << runs[r].name << "] build=" << std::fixed << std::setprecision(3) << build_s << "s"
                  << "  storage=" << (t.is_disk() ? "disk" : "memory");
        if (!runs[r].scan)
            std::cout << "  pages=" << si.tree_pages << " (leaf " << si.leaves << ", internal " << si.internals
                      << ", height " << si.height << ")";
        std::cout << "\n";
        print_stats(runs[r].name, total, queries.size(), q_s);
        if (t.is_disk()) std::cout << "           disk: physical page reads=" << t.io().reads() << " (buffer hits " << t.io().hits << ")\n";
        if (r == 0) reference = res;
        else if (res != reference) { mismatch = true; std::cout << "  !! results differ from first run\n"; }
        if (queries.size() == 1 && r + 1 == runs.size()) {
            std::cout << "\nmatches for \"" << queries[0] << "\" (" << res[0].size() << " total):\n";
            for (size_t i = 0; i < res[0].size() && (int)i < show; ++i)
                std::cout << "  " << t.str(res[0][i]) << "   (ed=" << edit_distance(queries[0], t.str(res[0][i])) << ")\n";
        }
    }
    if (runs.size() > 1) std::cout << "\nresult sets identical across modes: " << (mismatch ? "NO" : "yes") << "\n";
    return mismatch ? 1 : 0;
}

int main(int argc, char** argv) {
    try {
        return real_main(argc, argv);
    } catch (const IoError& e) {
        std::cerr << "I/O error: " << e.what() << " (run without --no-fallback to fall back to the in-memory tree)\n";
        return 3;
    }
}
