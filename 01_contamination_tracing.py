#!/usr/bin/env python3
"""
01_contamination_tracing.py
对应论文 2.3.2 同批次交叉污染的识别与溯源：
调用 samtools view 逐读段解析同批各样本回贴至优势物种完整线粒体基因组的 BAM 文件，
仅保留距读段任一末端 >= end_mask (默认 5 bp) 且 Phred 质量值 >= min_baseq (默认 30) 的碱基，
在共同覆盖可判位点上逐位比较各待检文库与高丰度基准文库的主导碱基（最高频碱基）。
"""
import argparse
import re
import subprocess
from collections import Counter, defaultdict

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def pileup_q30_endmask(bam_path, min_baseq=30, end_mask=5):
    counts = defaultdict(Counter)
    proc = subprocess.Popen(
        ["samtools", "view", "-F", "4", bam_path],
        stdout=subprocess.PIPE,
        text=True,
    )
    assert proc.stdout is not None
    for line in proc.stdout:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 11:
            continue
        pos = int(parts[3])
        cigar = parts[5]
        seq = parts[9].upper()
        qual = parts[10]
        rlen = len(seq)
        if cigar == "*" or rlen <= 2 * end_mask:
            continue

        q_idx = 0
        r_pos = pos
        for length_s, op in CIGAR_RE.findall(cigar):
            length = int(length_s)
            if op in ("M", "=", "X"):
                for k in range(length):
                    qi = q_idx + k
                    if qi >= end_mask and (rlen - 1 - qi) >= end_mask:
                        base = seq[qi]
                        bq = ord(qual[qi]) - 33
                        if base in ("A", "C", "G", "T") and bq >= min_baseq:
                            counts[r_pos + k][base] += 1
                q_idx += length
                r_pos += length
            elif op in ("I", "S"):
                q_idx += length
            elif op in ("D", "N"):
                r_pos += length
    proc.wait()
    if proc.returncode != 0:
        raise RuntimeError(f"samtools view failed on {bam_path}")
    return counts


def major_allele(counter, min_depth=2, min_frac=0.6):
    total = sum(counter.values())
    if total < min_depth:
        return None, 0, total
    base, top_n = counter.most_common(1)[0]
    if top_n / total < min_frac:
        return None, top_n, total
    return base, top_n, total


def main():
    ap = argparse.ArgumentParser(description="Whole-mitogenome Q30E5 major-allele contamination tracing.")
    ap.add_argument("--donor-id", required=True, help="High-abundance benchmark library ID (e.g., A3 or B11)")
    ap.add_argument("--donor-bam", required=True, help="Sorted BAM of benchmark library")
    ap.add_argument("--samples", nargs="+", required=True, help="Query libraries as ID=path/to/file.bam")
    ap.add_argument("--min-baseq", type=int, default=30, help="Minimum Phred base quality (default: 30)")
    ap.add_argument("--end-mask", type=int, default=5, help="Minimum distance from both read ends in bp (default: 5)")
    ap.add_argument("--min-depth", type=int, default=2, help="Minimum callable depth per site (default: 2)")
    ap.add_argument("--out", required=True, help="Output TSV summary of fixed variant loci and concordance")
    args = ap.parse_args()

    donor_pile = pileup_q30_endmask(args.donor_bam, args.min_baseq, args.end_mask)
    donor_major = {}
    for pos, cnt in donor_pile.items():
        b, top_n, tot = major_allele(cnt, min_depth=max(5, args.min_depth), min_frac=0.8)
        if b is not None:
            donor_major[pos] = (b, top_n, tot)

    rows = []
    for item in args.samples:
        sid, bam = item.split("=", 1)
        spile = pileup_q30_endmask(bam, args.min_baseq, args.end_mask)
        callable_sites = 0
        concordant = 0
        diff_loci = []
        for pos, (db, _, _) in sorted(donor_major.items()):
            if pos not in spile:
                continue
            sb, s_top, s_tot = major_allele(spile[pos], min_depth=args.min_depth, min_frac=0.6)
            if sb is None:
                continue
            callable_sites += 1
            if sb == db:
                concordant += 1
            else:
                diff_loci.append(f"{pos}:{db}->{sb}({s_top}/{s_tot})")

        conc_pct = (100.0 * concordant / callable_sites) if callable_sites else 0.0
        verdict = (
            "Independent_individual"
            if len(diff_loci) >= 2
            else ("Cross_sample_contamination_from_" + args.donor_id if callable_sites > 0 else "Uncallable")
        )
        rows.append((sid, callable_sites, concordant, len(diff_loci), f"{conc_pct:.2f}%", verdict, ";".join(diff_loci)))

    with open(args.out, "w", encoding="utf-8") as out:
        out.write("sample_id\tcallable_sites\tconcordant_sites\tdiff_sites\tconcordance_pct\tverdict\tdiff_loci_detail\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")
    print(f"[Done] Contamination tracing written to {args.out}")


if __name__ == "__main__":
    main()
