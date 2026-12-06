#!/usr/bin/env python3
"""把原始資料集轉成「每行一個字串」的文字檔，供 bench / bedtree_cli 使用。

輸入 (放在 data/)：
  dblp.xml.gz            DBLP 原始檔 (https://dblp.org/xml/)
  uniprot_sprot.dat.gz   UniProtKB/Swiss-Prot 原始檔
  name.basics.tsv.gz     IMDb 非商業資料集 (https://datasets.imdbws.com/)
  title.basics.tsv.gz    IMDb 非商業資料集

輸出 (data/)：
  dblp_authors.txt       作者名 (去重、去掉 DBLP 同名編號)
  dblp_titles.txt        論文標題 (去重、去掉結尾句點與行內標籤)
  uniprot_protein.txt    蛋白質序列 (去重、長度 <= --max-protein-len)
  imdb_actors.txt        演員名 (primaryProfession 含 actor 或 actress；去重)
  imdb_movies.txt        電影標題 (titleType == movie 的 primaryTitle；去重)

處理規則 (可用參數調整)：
  * DBLP 只取論文類紀錄 (article, inproceedings, proceedings, book, incollection,
    phdthesis, mastersthesis)；排除 www (作者個人頁) 與 data。
  * 作者名結尾的 " 0001" 這類編號是 DBLP 的同名消歧編號，不是名字的一部分，預設去掉。
  * 所有輸出都用固定 seed 打亂順序，所以 `--limit N` 取前 N 筆就是隨機抽樣。
  * 輸出為單位元組 (Latin-1)：C++ 程式以位元組當字元，這樣編輯距離才是以「字元」計算。
    超出 Latin-1 的字元會先做 NFKD 轉成 ASCII，仍無法轉換者變成 '?'。

用法：  python scripts/prepare_datasets.py            (在專案根目錄)
        python scripts/prepare_datasets.py --only uniprot
"""
import argparse
import gzip
import html
import os
import random
import re
import sys
import unicodedata

PUB = ("article", "inproceedings", "proceedings", "book", "incollection", "phdthesis", "mastersthesis")
TOKEN = re.compile(r"<(/?)(%s|www|data)(?:\s[^>]*)?>|<author(?:\s[^>]*)?>(.*?)</author>|<title(?:\s[^>]*)?>(.*?)</title>"
                   % "|".join(PUB))
TAGS = re.compile(r"<[^>]+>")
SPACES = re.compile(r"\s+")
DISAMBIG = re.compile(r"\s\d{4}$")


def to_latin1(s):
    """轉成每個字元都 <= 255 的字串。"""
    out = []
    for ch in s:
        if ord(ch) <= 255:
            out.append(ch)
        else:
            d = unicodedata.normalize("NFKD", ch).encode("ascii", "ignore").decode("ascii")
            out.append(d if d else "?")
    return "".join(out)


def clean(s):
    s = TAGS.sub("", s)
    s = html.unescape(s)
    s = SPACES.sub(" ", s).strip()
    return to_latin1(s)


def write_shuffled(items, path, seed):
    items = list(items)
    random.Random(seed).shuffle(items)
    with open(path, "w", encoding="latin-1", newline="\n") as f:
        for s in items:
            f.write(s + "\n")
    return items


def stats(name, items):
    n = len(items)
    avg = sum(len(s) for s in items) / max(n, 1)
    mx = max((len(s) for s in items), default=0)
    print("  %-22s strings=%d  avg_len=%.1f  max_len=%d" % (name, n, avg, mx))


def prepare_dblp(src, outdir, seed, keep_disambig):
    authors, titles = set(), set()
    in_pub = False
    pending = None  # 跨行的 <title ...>
    n_lines = 0
    with gzip.open(src, "rt", encoding="latin-1", newline="") as f:
        for line in f:
            n_lines += 1
            if pending is not None:
                pending += " " + line
                if "</title>" not in pending:
                    continue
                line, pending = pending, None
            elif "<title" in line and "</title>" not in line.split("<title", 1)[1]:
                pending = line
                continue
            for m in TOKEN.finditer(line):
                if m.group(2) is not None:
                    in_pub = (m.group(1) == "") and (m.group(2) in PUB)
                elif m.group(3) is not None:
                    if in_pub:
                        a = clean(m.group(3))
                        if not keep_disambig:
                            a = DISAMBIG.sub("", a)
                        if a:
                            authors.add(a)
                elif m.group(4) is not None:
                    if in_pub:
                        t = clean(m.group(4)).rstrip(".").strip()
                        if t:
                            titles.add(t)
            if n_lines % 10000000 == 0:
                print("  ...%d M lines, authors=%d titles=%d" % (n_lines // 1000000, len(authors), len(titles)), flush=True)
    print("DBLP: read %d lines" % n_lines)
    a = write_shuffled(authors, os.path.join(outdir, "dblp_authors.txt"), seed)
    stats("dblp_authors.txt", a)
    del authors
    t = write_shuffled(titles, os.path.join(outdir, "dblp_titles.txt"), seed + 1)
    stats("dblp_titles.txt", t)


def prepare_uniprot(src, outdir, seed, max_len):
    seqs = set()
    total = 0
    too_long = 0
    cur = None
    with gzip.open(src, "rt", encoding="ascii", errors="replace", newline="") as f:
        for line in f:
            if line.startswith("SQ   "):
                cur = []
            elif line.startswith("//"):
                if cur is not None:
                    total += 1
                    s = "".join(cur)
                    if len(s) > max_len:
                        too_long += 1
                    elif s:
                        seqs.add(s)
                cur = None
            elif cur is not None and line.startswith("     "):
                cur.append(line.replace(" ", "").strip())
    print("UniProt: %d entries, %d longer than %d (dropped), %d duplicates removed"
          % (total, too_long, max_len, total - too_long - len(seqs)))
    s = write_shuffled(seqs, os.path.join(outdir, "uniprot_protein.txt"), seed + 2)
    stats("uniprot_protein.txt", s)


def read_tsv(path):
    """逐列讀取 IMDb 的 tsv.gz：第一列是欄位名稱，之後每列回傳 (欄位名稱 -> 值) 的 list 與欄位順序。"""
    f = gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    header = f.readline().rstrip("\r\n").split("\t")

    def rows():
        for line in f:
            yield line.rstrip("\r\n").split("\t")
        f.close()

    return header, rows()


def prepare_imdb(outdir, seed):
    # 演員：name.basics.tsv.gz，欄位 nconst, primaryName, birthYear, deathYear, primaryProfession, knownForTitles
    actors = set()
    total = 0
    header, rows = read_tsv(os.path.join(outdir, "name.basics.tsv.gz"))
    ni, pi = header.index("primaryName"), header.index("primaryProfession")
    for c in rows:
        total += 1
        if len(c) <= max(ni, pi):
            continue
        profs = c[pi].split(",")
        if "actor" in profs or "actress" in profs:
            name = clean(c[ni])
            if name and name != "\\N":
                actors.add(name)
    print("IMDb name.basics: %d people, %d distinct actor/actress names" % (total, len(actors)))
    a = write_shuffled(actors, os.path.join(outdir, "imdb_actors.txt"), seed + 3)
    stats("imdb_actors.txt", a)
    del actors

    # 電影：title.basics.tsv.gz，欄位 tconst, titleType, primaryTitle, originalTitle, ...
    movies = set()
    total = 0
    n_movie = 0
    header, rows = read_tsv(os.path.join(outdir, "title.basics.tsv.gz"))
    ti, pi = header.index("titleType"), header.index("primaryTitle")
    for c in rows:
        total += 1
        if len(c) <= max(ti, pi) or c[ti] != "movie":
            continue
        n_movie += 1
        t = clean(c[pi])
        if t and t != "\\N":
            movies.add(t)
    print("IMDb title.basics: %d titles, %d movies, %d distinct movie titles" % (total, n_movie, len(movies)))
    m = write_shuffled(movies, os.path.join(outdir, "imdb_movies.txt"), seed + 4)
    stats("imdb_movies.txt", m)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--only", choices=["dblp", "uniprot", "imdb"], help="只處理其中一個")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--max-protein-len", type=int, default=2000)
    ap.add_argument("--keep-author-numbers", action="store_true", help="保留 DBLP 作者名結尾的同名編號")
    a = ap.parse_args()
    d = a.data_dir
    if a.only in (None, "dblp"):
        p = os.path.join(d, "dblp.xml.gz")
        if not os.path.exists(p):
            sys.exit("missing " + p)
        prepare_dblp(p, d, a.seed, a.keep_author_numbers)
    if a.only in (None, "uniprot"):
        p = os.path.join(d, "uniprot_sprot.dat.gz")
        if not os.path.exists(p):
            sys.exit("missing " + p)
        prepare_uniprot(p, d, a.seed, a.max_protein_len)
    if a.only in (None, "imdb"):
        for n in ("name.basics.tsv.gz", "title.basics.tsv.gz"):
            if not os.path.exists(os.path.join(d, n)):
                sys.exit("missing " + os.path.join(d, n))
        prepare_imdb(d, a.seed)


if __name__ == "__main__":
    main()
