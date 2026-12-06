# Bed-tree 與 Bed⁺-tree（two-resolution gram signatures）實作

- **Bed-tree（baseline）**：B+-tree 的 key 是「L 維 n-gram 計數向量的 z-order」，內部節點用 key 區間推出的上下界算編輯距離下界來剪枝。
- **Bed⁺-tree（proposal）**：排序仍用低維 key（L=4），但每個 leaf entry 額外存一個高維 signature（S=64 個 bucket 的計數），進入昂貴的 DP 之前先用它算下界過濾。
- 兩者共用同一份程式（`BedTree` 類別），差別只有 `sig` 參數：`sig=0` 是 Bed-tree，`sig>0` 是 Bed⁺-tree。

實驗設計、預期與實際結果見 [docs/EXPERIMENTS.md](docs/EXPERIMENTS.md)。

## 使用的資料庫系統與資料集

- **資料庫系統：沒有使用任何資料庫系統（無 SQLite / PostgreSQL / MySQL 等）。** B+-tree 是自己寫的，因為 Bed-tree 需要自訂的內部節點走訪與剪枝，一般 DBMS 的索引介面做不到。儲存方式有兩種，用 `--storage` 切換：
  - `mem`（預設）：純記憶體版 [include/BedTree.h](include/BedTree.h)，「I/O」只是用「讀到的節點數（一個節點 = 一個 4096-byte page）」估計。
  - `disk`：磁碟版 [include/PagedBedTree.h](include/PagedBedTree.h)，節點是真正的 page，存在暫存檔裡，經過 LRU buffer pool 讀寫，實驗量測的是「實際從檔案讀進來的 page 數」。**磁碟版出任何問題（開不了檔、磁碟滿、字串比一頁長）都會自動退回記憶體版**，見下方「磁碟版」一節。
- **資料集**：一個合成資料集、五個真實資料集（真實資料集檔案很大，不放進 git，用 `scripts/prepare_datasets.py` 從原始檔產生，步驟見下）。

| 檔案 | 內容 | 用途 |
|---|---|---|
| `data/sample_words.txt` | 手寫 61 個英文單字 / 人名 / 常見拼錯字 | 教學、手動測試 |
| `data/sample_queries.txt` | 7 個手寫 query | 教學 |
| `data/sample_pairs.txt` | 13 組字串對與正確編輯距離 | 測 `ed_tool` |
| `data/words_syn.txt` | **合成**單字 370,105 筆（`gen_data words --count 370105 --seed 1`，平均長度 13.1，最長 20） | E1–E8、磁碟版 D1–D5 |
| `data/dblp_titles.txt` | DBLP 論文標題 | 磁碟版（取 100,000 筆樣本） |
| `data/dblp_authors.txt` | DBLP 作者名 | 磁碟版（取 300,000 筆樣本） |
| `data/imdb_actors.txt` | IMDb 演員名 | 磁碟版（取 300,000 筆樣本） |
| `data/imdb_movies.txt` | IMDb 電影片名 | 磁碟版（取 300,000 筆樣本） |
| `data/uniprot_protein.txt` | UniProt Swiss-Prot 蛋白質序列 | 磁碟版（取 100,000 筆樣本） |

`words_syn.txt` 是用「音節」隨機組成的假單字，筆數刻意對齊 proposal 提到的 370,105，但**不是真實詞庫**，分佈與真實資料不同（見實驗報告的限制）。要換成別的資料：準備一個「每行一個字串」的文字檔，所有工具的 `--data` 都可以直接用。

### 取得真實資料集（clone 後要自己做）

1. 下載原始檔，放進 `data/`：
   - DBLP：<https://dblp.org/xml/dblp.xml.gz>（約 1.1 GB；同目錄的 `dblp.dtd` 也一併下載）
   - UniProt Swiss-Prot：<https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.dat.gz>（約 0.7 GB）
   - IMDb 非商業資料集：<https://datasets.imdbws.com/name.basics.tsv.gz>（約 0.3 GB）與 <https://datasets.imdbws.com/title.basics.tsv.gz>（約 0.23 GB）
2. 在專案根目錄執行（需要 Python 3；標準函式庫即可，串流讀取 .gz，不用先解壓縮）：

```bash
python scripts/prepare_datasets.py              # 全部
python scripts/prepare_datasets.py --only uniprot   # 只處理其中一個
```

   輸出的 `.txt` 已去重並以固定 seed 打亂，所以 `--limit N` 取前 N 筆就是隨機抽樣。處理規則見腳本開頭說明。實驗用的樣本大小見 [docs/EXPERIMENTS.md](docs/EXPERIMENTS.md) 第 10 節。
3. 版權與授權以各資料來源為準（IMDb 資料僅限非商業用途），所以這些檔案都在 `.gitignore` 中。

### 磁碟空間需求

| 項目 | 大小 |
|---|---|
| 原始下載檔（4 個 .gz，加 DBLP 的 dtd） | 約 2.4 GB |
| 處理後的 `.txt`（五個真實資料集） | 約 1.0 GB（`dblp_titles.txt` 就佔 685 MB） |
| 合成 `words_syn.txt` | 5.6 MB |
| 實驗輸出 `results/` | 不到 1 MB（CSV 與 log） |
| 磁碟版索引暫存檔（執行時才存在，結束自動刪除） | 每個索引 13–93 MB，見下表 |

只要跑實驗、不重新處理原始資料，只需要處理後的 `.txt`（約 1 GB）；處理完之後原始 `.gz` 可以刪掉。磁碟版暫存檔大小為（tree 頁數 + heap 頁數）× 4,096 bytes，下表是實驗實際使用的樣本大小（S=64 的 Bed⁺；Bed-tree 為 S=0）：

| 資料集（筆數） | Bed-tree 索引 + heap | Bed⁺-tree 索引 + heap |
|---|---|---|
| 合成單字（370,105） | 15.2 MB | 42.6 MB |
| DBLP 標題（100,000） | 18.5 MB | 26.0 MB |
| DBLP 作者（300,000） | 13.3 MB | 35.5 MB |
| IMDb 演員（300,000） | 12.8 MB | 34.9 MB |
| IMDb 電影（300,000） | 16.2 MB | 38.3 MB |
| UniProt（100,000） | 85.2 MB | 93.3 MB |

`bench_disk` 一次只存在少數幾個索引，整個流程的暫存檔高峰不到 0.3 GB，預留 1 GB 就很夠。若不加 `--limit` 跑整份資料，大小約依筆數等比例放大（例如 4,213,941 筆的作者全集，Bed⁺ 約 0.5 GB）。暫存檔預設在系統暫存目錄（Windows：`%TEMP%`），請確認該磁碟有空間，或用 `--workdir` 指定。磁碟滿時會自動退回記憶體版（見下方「磁碟版」），記憶體版要把整棵樹放進 RAM。

## 環境與建置

需要 g++（C++14）。我在 Windows 11 + MinGW g++ 6.3.0 上開發與驗證；該版本不支援完整 C++17，所以程式用 C++14。**不需要 make 或 cmake。**

Git Bash / Linux：

```bash
bash scripts/build.sh
```

PowerShell：

```powershell
.\scripts\build.ps1
```

執行檔會放在 `build/`（Windows 上是 `.exe`，以下指令省略副檔名即可在 Git Bash 執行；PowerShell 用 `.\build\xxx.exe`）。

`CMakeLists.txt` 也有提供，但**這台機器沒有 make / MSVC，所以 CMake 沒有實際驗證過**，請以建置腳本為準。

## 每個小功能的單獨執行方式

以下範例輸出都是實際執行過的結果（雜湊值依本專案固定的 FNV-1a 演算法，跨平台一致）。

### 1. 編輯距離 `ed_tool`

```bash
./build/ed_tool kitten sitting                 # 精確編輯距離 = 3
./build/ed_tool kitten sitting --tau 2         # 帶門檻驗證：超過門檻回傳 tau+1，並提示 ed > 2
./build/ed_tool kitten sitting --table         # 印出完整 DP 矩陣
./build/ed_tool --file data/sample_pairs.txt   # 批次對照預期值，最後印 13/13 passed
```

`--file` 每行格式：`字串1<TAB>字串2<TAB>預期距離`，`#` 開頭為註解。這個模式同時檢查「帶門檻的 `verify_ed`」在 tau=0..6 下與精確版一致。

### 2. n-gram 與 bucket 向量 `gram_tool`

```bash
./build/gram_tool "Jim Gray"                          # n=2, L=4
./build/gram_tool "Jim Gray" --n 3 --L 8 --sig 64     # 同時顯示 64 維 signature
```

會列出每個 n-gram（頭尾補 `#`，共 |s|+n-1 個）、它落在哪個 bucket、L 維計數向量、z-order key，以及 signature 的非零 bucket。signature 的總和必等於 n-gram 數。

### 3. z-order 與下界 `zorder_tool`

```bash
./build/zorder_tool encode --B 2 3 2 1 3              # -> 11011011（論文 Figure 2）
./build/zorder_tool decode --L 4 --B 2 11011011       # -> 3 2 1 3
./build/zorder_tool bounds --L 4 --B 2 11011011 11011110   # 每個 bucket 的 [lb,ub]（論文 Figure 3）
./build/zorder_tool lb --q "Jam Gray" --s1 "Jim Gray" --s2 "Jim Grey" --L 4
```

`bounds` 的輸出中，第 1 個 bucket 為 `[3, 3]`，與論文一致。若上界等於該維能表示的最大值，會標示 saturated：代表「≥ 該值」，下界計算會把它當作無上界，以保證不會漏答案。
`lb` 會印出 query 到「以 s1、s2 的 key 為端點的區間」的下界，並列出兩端字串的真實距離作對照（下界必須 ≤ 區間內任何字串的真實距離）。

### 4. B+-tree `bptree_tool`（key 用整數，方便觀察）

```bash
./build/bptree_tool insert 5 3 9 1 7 8 2 6 4 --leaf-cap 3 --internal-cap 3       # 依序插入並印出樹與不變量檢查
./build/bptree_tool erase 5 3 9 1 7 --leaf-cap 3 --internal-cap 3 --del 3,9       # 刪除
./build/bptree_tool bulk 20 --leaf-cap 4 --internal-cap 3                         # bulk load 1..20
./build/bptree_tool random --count 20000 --leaf-cap 8 --internal-cap 6            # 隨機插入/刪除，對照 std::set
```

`random` 會每 1000 次操作檢查一次結構不變量（排序、容量、各子樹 lo/hi 正確、所有 leaf 同深度），最後比對內容與 `std::set` 是否一致。

### 5. 資料產生 `gen_data`

```bash
./build/gen_data words  --count 370105 --seed 1 --out data/words_syn.txt
./build/gen_data names  --count 100000 --seed 1 --out data/names_syn.txt
./build/gen_data titles --count 50000  --seed 1 --out data/titles_syn.txt
./build/gen_data queries --data data/sample_words.txt --count 20 --edits 2 --seed 7 --out data/q_demo.txt
```

`queries` 會從資料集中抽字串並隨機編輯 `--edits` 次。固定 seed 可重現。

### 6. 建索引並查詢 `bedtree_cli`

```bash
# 三種方法同時跑並比對結果是否一致
./build/bedtree_cli --data data/sample_words.txt --q recieve --tau 2 --compare

# 只跑一種：scan / bed / bedplus
./build/bedtree_cli --data data/sample_words.txt --q "Jon Smyth" --tau 2 --mode bedplus --L 4 --sig 64

# 一次跑一個 query 檔
./build/bedtree_cli --data data/words_syn.txt --queries data/sample_queries.txt --tau 1 --compare
```

選項：`--n` gram 長度、`--L` 排序維度、`--sig` signature 維度、`--page` 模擬 page bytes、`--show` 最多列出幾筆結果。輸出的統計欄位：

| 欄位 | 意義 |
|---|---|
| `nodes` (internal / leaf) | 讀到的節點數，視為 page 讀取數 |
| `entries_scanned` | 在讀到的 leaf 內檢查的 entry 數 |
| `pruned_key` | 被 L 維 key 向量下界濾掉的數量 |
| `pruned_sig` | 被 signature 下界濾掉的數量（只有 Bed⁺） |
| `len_skip` | 長度差 > tau 直接略過 |
| `DP` | 真正跑 DP 驗證的次數 |

#### Top-k 查詢（論文 Algorithm 4）

找出與 query 編輯距離最小的 k 個字串。做法是範圍查詢加一個 max-heap，heap 頂端（第 k 名）的距離就是動態門檻，下界超過門檻的子樹直接剪掉。

```bash
./build/bedtree_cli --op topk --data data/sample_words.txt --q "M. Stone" --k 3
./build/bedtree_cli --op topk --data data/sample_words.txt --q recieve --k 4 --best-first
./build/bedtree_cli --op topk --data data/words_syn.txt --queries data/sample_queries.txt --k 10 --mode bedplus
```

- 預設用論文的走訪順序（子節點依 key 順序）。`--best-first` 是我加的小變化：每個節點先走下界最小的子節點，門檻較早變小，結果相同。
- 第 k 名附近若有距離相同的字串，哪一個入選是任意的；所以正確性以「距離序列」與暴力搜尋相同為準。
- 預設會同時跑 scan / bed / bedplus 並檢查距離序列是否一致。

#### All-pairs join（論文 Algorithm 5）

找出所有編輯距離 ≤ τ 的字串對。依賴 pairwise lower bounding：兩個節點的 key 區間之間的下界 > τ，就把整個節點對剪掉。

```bash
# 自我 join（只回傳 id1 < id2 的配對）
./build/bedtree_cli --op join --data data/sample_words.txt --tau 1

# 兩個集合的 join
./build/bedtree_cli --op join --data data/sample_words.txt --data2 data/sample_queries.txt --tau 2
```

join 的統計欄位意義不同：`node_pairs` 是展開的節點對數，`pruned_node_pairs` 是被剪掉的節點對數，`entry_pairs` 是葉子內檢查過的 entry 對數。

### 7. 測試 `test_all`

```bash
./build/test_all            # 全部 (約 1.5 分鐘，目前 312,562 個檢查)
./build/test_all ed         # 只測編輯距離
./build/test_all gram       # n-gram / bucket 向量
./build/test_all zorder     # z-order 編碼、解碼、區間界
./build/test_all bptree     # B+-tree 對照 std::set 與不變量
./build/test_all bounds     # 下界永遠 <= 真實編輯距離
./build/test_all bedtree    # Bed-tree / Bed⁺-tree 與暴力搜尋結果完全相同 (含插入刪除後)
./build/test_all pairbounds # 兩個區間之間 (join 用) 的下界永遠 <= 真實編輯距離
./build/test_all topk       # top-k 與「全部算編輯距離再排序」的距離序列相同 (兩種走訪順序、含更新後)
./build/test_all join       # 自我 join / 兩集合 join 與雙迴圈逐對計算完全相同 (含更新後、兩棵高度不同的樹)
```

最重要的是 `bounds`、`pairbounds`、`bedtree`、`topk`、`join`：前兩者驗證所有下界都合法，後三者驗證端到端不漏、不多答案，涵蓋多種 (n, L, signature 維度, page 大小, 字串長度) 組合，包括字串很長造成計數飽和的情況。
我也做過變異測試：故意把下界公式改壞（或把 top-k 的剪枝條件改嚴），相關測試會大量失敗，所以它們確實有抓錯能力。（其中 `pairbounds` 一開始太弱、改壞後仍全過，我已改成用「排序後的窄區間」測試，再驗證改壞後會失敗。）

### 8. 實驗 `bench`

```bash
./build/bench e2 --data data/words_syn.txt --qcount 100 --reps 2      # 主要比較
./build/bench all --data data/words_syn.txt --qcount 100 --reps 2     # 全部 (約 8 分鐘)
./build/bench e1 --data data/words_syn.txt --limit 50000 --qcount 50  # 小資料快速試跑
./build/bench e7 --data data/words_syn.txt --qcount 100 --reps 2      # top-k (全部資料約 10–15 分鐘；可加 --limit 縮小)
./build/bench e8 --data data/words_syn.txt --taus 1,2 --join-sizes 10000,20000,40000   # join
```

子命令 `e1`…`e8` 說明見 [docs/EXPERIMENTS.md](docs/EXPERIMENTS.md)。CSV 會寫到 `--out` 指定的資料夾（預設 `results/`，需已存在）。**每個實驗都會對照暴力搜尋檢查結果**，結尾會印 `TOTAL queries whose result differed from brute force`，不是 0 時程式回傳非 0。

## 磁碟版（page file + buffer pool）與退回機制

**怎麼用**（`bedtree_cli`、`bench_disk` 都支援；預設仍是記憶體版，行為不變）：

```bash
# 磁碟版，buffer pool 8 MB，結束時會印實際讀了幾個 page
./build/bedtree_cli --data data/words_syn.txt --q "recieve" --tau 2 --compare --storage disk --pool-mb 8
# 繞過作業系統檔案快取 (讓讀取次數與時間更接近真實磁碟)
./build/bedtree_cli --data data/words_syn.txt --q "recieve" --tau 2 --compare --storage disk --direct
# 故意讓磁碟失敗 (目錄不存在)：會印出原因並自動改用記憶體版，結果仍然正確
./build/bedtree_cli --data data/sample_words.txt --q "recieve" --tau 2 --storage disk --workdir no_such_dir
# 同樣情況但不要退回、直接報錯
./build/bedtree_cli --data data/sample_words.txt --q "recieve" --tau 2 --storage disk --workdir no_such_dir --no-fallback
```

**設計重點**
- 索引檔 (`bedtree_<pid>_<n>.idx`) 與原始資料 heap 檔 (`.heap`，給「不用索引的全掃描」對照組用) 預設放在系統暫存目錄，程式結束自動刪除；用 `--workdir` 改位置。**不要放在 OneDrive / Dropbox 之類的同步資料夾。**
- 每個樹節點 = 一個 page（預設 4096 bytes）；字串存在 leaf entry 裡，所以 Bed⁺ 多存的 signature 會讓頁數增加（約 4 倍）。單一字串必須放得進一頁，否則改用 `--page 8192`（或讓它退回記憶體版）。
- 主要指標是 **physical page reads**（真的送到檔案的讀取次數）；時間是次要指標，因為作業系統檔案快取會讓一般 I/O 的時間偏樂觀，加 `--direct` 可以繞過（Windows: `FILE_FLAG_NO_BUFFERING`；Linux/macOS 的 direct I/O 尚未實作，`--direct` 會被忽略）。
- 索引檔不支援關閉後重新開啟，每次執行都重新建樹。

**退回機制**：`--storage disk` 時，建檔、建樹、更新或查詢過程中任何 `IoError`（開不了檔、磁碟滿、字串過長…）都會讓 `Engine` 用保存的字串副本重建記憶體版並繼續，stderr 會印出原因；`--no-fallback` 則直接報錯。`bench_disk` 遇到退回會**跳過該實驗**，不會把記憶體的數字當成磁碟的。

**測試**：

```bash
./build/test_paged            # 全部 (數秒)
./build/test_paged pager      # MemoryPager / FilePager 讀寫、讀未寫過的頁 = 全 0、錯誤丟 IoError
./build/test_paged pool       # LRU、dirty 寫回、pin 的頁不會被換出
./build/test_paged tree       # 六種設定下，range / top-k / 自我 join / 兩集合 join 對照暴力搜尋與記憶體版
./build/test_paged update     # 大量插入 (多次分裂) 與刪除後仍正確；清空快取後從磁碟讀回仍正確
./build/test_paged fallback   # 磁碟失敗時退回記憶體版、--no-fallback 丟例外、字串過長時退回
```

**實驗**：`bench_disk d1|d2|d3|d4|d5|all`（d5 掃描 signature 大小，用 `--sigs 16,32,64`），說明與結果見 [docs/EXPERIMENTS.md](docs/EXPERIMENTS.md) 第 10 節。

```bash
./build/bench_disk d1 --data data/words_syn.txt --limit 100000 --qcount 50 --pool-mb 1,8,64 --direct --out results
```

## 程式結構

```
include/EditDistance.h   編輯距離：完整 DP 與帶門檻的 band DP (verify_ed)
include/StringMapper.h   n-gram、64-bit hash、L 維 / S 維 bucket 向量 (src/StringMapper.cpp)
include/ZOrder.h         z-order 編碼/解碼、key 區間的每維上下界、Eq.(4) 下界
include/BPlusTree.h      自製 B+-tree：insert / erase / bulk load / 不變量檢查
include/Pager.h          page 檔案層：MemoryPager / FilePager (Win32 或 pread/pwrite，可選 direct I/O)
include/BufferPool.h     LRU buffer pool：pin/unpin、dirty 寫回、cold cache (drop_all)
include/PagedBedTree.h   磁碟版 Bed-tree / Bed+-tree (page 格式見檔頭註解)
include/Engine.h         統一介面：mem / disk / memdisk，磁碟失敗自動退回記憶體版
include/BedTree.h        (記憶體版) BedTree 類別：sig=0 → Bed-tree，sig>0 → Bed+-tree；
                         range_query / topk_query / join，以及對照用的 scan_query / scan_topk / scan_join
include/Cli.h            參數解析、讀檔、計時 (工具共用)
src/tools/*.cpp          各個命令列工具與 bench
tests/test_all.cpp       單元測試與暴力搜尋對照 (記憶體版)
tests/test_paged.cpp     磁碟版：pager、buffer pool、查詢 / 更新 / join 對照暴力搜尋與記憶體版、退回機制
scripts/                 建置腳本
```

## 重要實作細節

- **下界**：一次編輯最多改變 n 個 n-gram，所以 `ED ≥ ceil( max(Σ_{q>ub}(q−ub), Σ_{lb>q}(lb−q)) / n )`。
- **z-order key**：最多 256 bit；每維 bit 數預設 `min(8, 256/L)`（L=64 時為 4 bit）。計數超過上限時「飽和」，飽和維度的上界視為無限大，才不會漏答案。
- **兩組向量用同一個 hash**：L 整除 S 時，L 維向量就是 S 維 signature 的摺疊。
- **signature 存成 uint8**：字串的 n-gram 數 > 255 時該 entry 標記為不可用（跳過 signature 過濾），避免飽和造成誤判。
- **節點容量**依 page 大小與 entry 大小計算（entry = key bytes + id + 估計字串長度 + signature bytes），所以 Bed⁺ 的 leaf 容量較小、頁數較多，這就是 proposal 提到的額外儲存成本。
- **刪除是 lazy 的**：只移除空節點，不做 merge / redistribute。
- 驗證步驟 `verify_ed` 與暴力搜尋都先做長度差檢查（長度差 > tau 直接排除），三種方法一致，所以比較是公平的，但這也讓 scan 比「純 DP」快很多。
