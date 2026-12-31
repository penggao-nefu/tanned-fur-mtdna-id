#!/usr/bin/env python3
"""
02_five_criteria_poisson.py
对应论文 2.3.3 (五项判据筛选低丰度内源序列) 与 2.3.4 (同批背景单侧泊松检验)：
1. 物种唯一零错配零缺口匹配；
2. 污染近似序列过滤 (与同批污染物种参考序列差异 <= 1 bp)；
3. 比对长度过滤 (有效比对长度 >= 读段全长 90%)；
4. 序列去重 (同一文库内完全相同序列按 SHA-256 仅记 1 次唯一支持)；
5. 全基因组空间离散度核验 (250 bp 非重叠窗口覆盖 >= 4 个且最外侧跨度 >= 1,000 bp)；
6. 单侧泊松检验：调用 scipy.stats.poisson.sf(k - 1, lambda) 计算 P(X >= k)。
"""
import argparse
import csv
import gzip
import hashlib
from collections import defaultdict
from scipy.stats import poisson


def load_ref_species_map(path):
    rmap = {}
    with open(path, "r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            rid = row.get("reference_id") or row.get("ref_id")
            sp = row.get("normalized_species") or row.get("species")
            if rid and sp:
                rmap[rid] = sp
    return rmap


def load_fastq_seqs(fq_gz):
    opener = gzip.open if fq_gz.endswith(".gz") else open
    info = {}
    with opener(fq_gz, "rt", encoding="utf-8") as fh:
        while True:
            hdr = fh.readline()
            if not hdr:
                break
            seq = fh.readline().strip().upper()
            fh.readline()
            qual = fh.readline().strip()
            rid = hdr[1:].split()[0]
            core_q = qual[5:-5] if len(qual) > 10 else ""
            q30_ok = bool(core_q) and (min(ord(c) - 33 for c in core_q) >= 30)
            info[rid] = (seq, q30_ok)
    return info


def evaluate_blast(blast_tsv, rmap, fq_info, contaminants, min_cov_frac=0.90):
    per_read = defaultdict(list)
    with open(blast_tsv, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            qseqid, sseqid = p[0], p[1]
            aln_len = int(p[3])
            mismatch = int(p[4])
            gapopen = int(p[5])
            sstart, send = int(p[8]), int(p[9])
            qlen = int(p[12])
            if aln_len < qlen * min_cov_frac:
                continue
            sp = rmap.get(sseqid)
            if not sp:
                continue
            diff = mismatch + gapopen + (qlen - aln_len)
            per_read[qseqid].append((sp, diff, min(sstart, send), max(sstart, send)))

    sp_seen_sha = defaultdict(set)
    sp_windows = defaultdict(set)
    sp_q30_windows = defaultdict(set)
    sp_coords = defaultdict(list)

    for rid, hits in per_read.items():
        if any(sp in contaminants and diff <= 1 for sp, diff, _, _ in hits):
            continue
        zero_hits = [(sp, s0, s1) for sp, diff, s0, s1 in hits if diff == 0]
        zero_species = {sp for sp, _, _ in zero_hits}
        if len(zero_species) != 1:
            continue
        target_sp = next(iter(zero_species))
        seq, q30_ok = fq_info.get(rid, (rid, False))
        sha = hashlib.sha256(seq.encode("ascii")).hexdigest()
        if sha in sp_seen_sha[target_sp]:
            continue
        sp_seen_sha[target_sp].add(sha)

        s0, s1 = zero_hits[0][1], zero_hits[0][2]
        win = (s0 - 1) // 250
        sp_windows[target_sp].add(win)
        if q30_ok:
            sp_q30_windows[target_sp].add(win)
        sp_coords[target_sp].append((s0, s1))

    summary = {}
    for sp, shas in sp_seen_sha.items():
        starts = [c[0] for c in sp_coords[sp]]
        ends = [c[1] for c in sp_coords[sp]]
        span_bp = (max(ends) - min(starts) + 1) if starts else 0
        summary[sp] = {
            "k": len(shas),
            "w": len(sp_windows[sp]),
            "qw": len(sp_q30_windows[sp]),
            "span_bp": span_bp,
        }
    return summary


def main():
    ap = argparse.ArgumentParser(description="Five-criteria short-read filtering and upper-tail Poisson test.")
    ap.add_argument("--sample-blast", required=True)
    ap.add_argument("--sample-fastq", required=True)
    ap.add_argument("--sample-total-reads", type=int, required=True, help="N_sample")
    ap.add_argument("--bg-blast", required=True)
    ap.add_argument("--bg-fastq", required=False, default=None)
    ap.add_argument("--bg-total-reads", type=int, required=True, help="N_bg")
    ap.add_argument("--ref-map", required=True, help="panel_inventory.tsv")
    ap.add_argument("--contaminant-species", nargs="*", default=[], help="Batch donor species to exclude via Criterion 2")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    rmap = load_ref_species_map(args.ref_map)
    contaminants = set(args.contaminant_species)
    sample_fq = load_fastq_seqs(args.sample_fastq)
    bg_fq = load_fastq_seqs(args.bg_fastq) if args.bg_fastq else {}

    sample_res = evaluate_blast(args.sample_blast, rmap, sample_fq, contaminants)
    bg_res = evaluate_blast(args.bg_blast, rmap, bg_fq, contaminants)

    rows = []
    for sp, st in sample_res.items():
        k = st["k"]
        b_bg = max(1, bg_res.get(sp, {}).get("k", 0))
        lam = args.sample_total_reads * (b_bg / args.bg_total_reads)
        p_val = float(poisson.sf(k - 1, lam))
        pass_c5 = (st["qw"] >= 4 and st["span_bp"] >= 1000)
        rows.append((sp, k, st["w"], st["qw"], st["span_bp"], b_bg, f"{lam:.4f}", f"{p_val:.3e}", "PASS" if pass_c5 else "FAIL_C5"))

    rows.sort(key=lambda r: (0 if r[8] == "PASS" else 1, float(r[7]), -r[1]))
    with open(args.out, "w", encoding="utf-8") as out:
        out.write("species\tunique_k\twindows_250bp\tq30_windows_250bp\tspan_bp\tbg_support\texpected_lambda\tpoisson_p\tcriterion5_status\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")
    print(f"[Done] Five-criteria + Poisson test results saved to {args.out}")


if __name__ == "__main__":
    main()
