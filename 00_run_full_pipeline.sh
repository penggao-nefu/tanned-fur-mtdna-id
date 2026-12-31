#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# 深度鞣制毛干纯线粒体物种鉴定与污染矫正全流程命令 (对应论文 2.3.1 - 2.3.4)
# ==============================================================================

THREADS=8
SAMPLE="A5"
R1="raw/${SAMPLE}_R1.fq.gz"
R2="raw/${SAMPLE}_R2.fq.gz"
REF_DOMINANT="refs/Lynx_rufus_mt.fa"
REF_BROAD="refs/broad1681_mt.fa"
REF_BROAD_DB="refs/broad1681_blastdb"
REF_COI_DB="refs/coi_blastdb"
REF_CYTB_DB="refs/cytb_blastdb"
OUT="work/${SAMPLE}"
mkdir -p "${OUT}"

# 2.3.1 (1) 读段合并、校正与末端损伤评估 (fastp v1.3.6, BWA v0.7.19-r1273, SAMtools v1.23, mapDamage v2.2.3)
fastp -i "${R1}" -I "${R2}" \
  --merge --merged_out "${OUT}/merged.fq.gz" \
  --overlap_len_require 15 --length_required 25 --qualified_quality_phred 20 \
  --thread "${THREADS}" -j "${OUT}/fastp_merge.json" -h "${OUT}/fastp_merge.html"

bwa aln -l 1024 -n 0.05 -o 2 -t "${THREADS}" "${REF_DOMINANT}" "${OUT}/merged.fq.gz" > "${OUT}/dmg.sai"
bwa samse "${REF_DOMINANT}" "${OUT}/dmg.sai" "${OUT}/merged.fq.gz" \
  | samtools sort -@ "${THREADS}" -o "${OUT}/dmg.bam" -
mapDamage -i "${OUT}/dmg.bam" -r "${REF_DOMINANT}" -d "${OUT}/mapdamage" --no-stats

# 2.3.1 (2) 末端修剪 (fastp)
fastp -i "${OUT}/merged.fq.gz" -o "${OUT}/trimmed.fq.gz" \
  --trim_front1 2 --trim_tail1 2 \
  --disable_adapter_trimming --disable_quality_filtering \
  --length_required 25 --thread "${THREADS}" \
  -j "${OUT}/fastp_trim.json" -h "${OUT}/fastp_trim.html"

# 2.3.1 (3) 多 k-mer 无参从头组装 (MEGAHIT v1.2.9)
megahit -r "${OUT}/trimmed.fq.gz" \
  --k-list 15,19,23,27,31 --min-count 2 --min-contig-len 120 \
  -t "${THREADS}" -o "${OUT}/megahit"

# 2.3.1 (4) 组装质量控制：回贴计算深度并掩蔽 <3x 碱基为 N (BWA + SAMtools depth)
CONTIGS="${OUT}/megahit/final.contigs.fa"
bwa index "${CONTIGS}"
bwa aln -l 1024 -n 0.05 -t "${THREADS}" "${CONTIGS}" "${OUT}/trimmed.fq.gz" > "${OUT}/asm.sai"
bwa samse "${CONTIGS}" "${OUT}/asm.sai" "${OUT}/trimmed.fq.gz" \
  | samtools sort -@ "${THREADS}" -o "${OUT}/asm.bam" -
samtools depth -a "${OUT}/asm.bam" > "${OUT}/asm.depth.tsv"

python3 - "${CONTIGS}" "${OUT}/asm.depth.tsv" "${OUT}/masked.contigs.fa" << 'PY'
import sys
from collections import defaultdict
fa, dep, outp = sys.argv[1:4]
d = defaultdict(dict)
for line in open(dep):
    c, p, v = line.split("\t")[:3]
    d[c][int(p)] = int(v)
with open(outp, "w") as out:
    name, buf = None, []
    for line in open(fa):
        s = line.strip()
        if s.startswith(">"):
            if name:
                seq = "".join(b if d[name].get(i, 0) >= 3 else "N" for i, b in enumerate("".join(buf).upper(), 1))
                out.write(f">{name}\n{seq}\n")
            name, buf = s[1:].split()[0], []
        elif s:
            buf.append(s)
    if name:
        seq = "".join(b if d[name].get(i, 0) >= 3 else "N" for i, b in enumerate("".join(buf).upper(), 1))
        out.write(f">{name}\n{seq}\n")
PY

# 2.3.1 (5) 物种初筛 (BLAST+ v2.17.0+, blastn)
for DB_PAIR in "coi:${REF_COI_DB}" "cytb:${REF_CYTB_DB}" "mt:${REF_BROAD_DB}"; do
  TAG="${DB_PAIR%%:*}"
  DB="${DB_PAIR#*:}"
  blastn -task blastn -query "${OUT}/masked.contigs.fa" -db "${DB}" \
    -max_target_seqs 100 -num_threads "${THREADS}" \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore" \
    > "${OUT}/screen_${TAG}.blast.tsv"
done

# 2.3.2 同批次交叉污染识别与溯源 (BWA + SAMtools + 01_contamination_tracing.py)
bwa aln -l 1024 -n 0.05 -t "${THREADS}" "${REF_DOMINANT}" "${OUT}/trimmed.fq.gz" > "${OUT}/dom.sai"
bwa samse "${REF_DOMINANT}" "${OUT}/dom.sai" "${OUT}/trimmed.fq.gz" \
  | samtools sort -@ "${THREADS}" -o "${OUT}/dom.bam" -
# python3 01_contamination_tracing.py \
#   --donor-id A3 --donor-bam work/A3/dom.bam \
#   --samples A1=work/A1/dom.bam A2=work/A2/dom.bam A4=work/A4/dom.bam A5=work/A5/dom.bam A6=work/A6/dom.bam \
#   --min-baseq 30 --end-mask 5 --min-depth 2 --out work/cohortA_contamination_audit.tsv

# 2.3.3 & 2.3.4 短读段招募、五项判据筛选与单侧泊松检验 (BWA + BLAST+ blastn-short + 02_five_criteria_poisson.py)
bwa aln -l 1024 -n 0.06 -t "${THREADS}" "${REF_BROAD}" "${OUT}/trimmed.fq.gz" > "${OUT}/broad.sai"
bwa samse -n 1000 "${REF_BROAD}" "${OUT}/broad.sai" "${OUT}/trimmed.fq.gz" \
  | samtools view -F 4 - \
  | awk '!seen[$1]++ {print ">"$1"\n"$10}' > "${OUT}/recruited.fa"

blastn -task blastn-short -query "${OUT}/recruited.fa" -db "${REF_BROAD_DB}" \
  -evalue 1e-3 -max_target_seqs 60 -num_threads "${THREADS}" \
  -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
  > "${OUT}/recruited.blast.tsv"
# python3 02_five_criteria_poisson.py \
#   --sample-blast "${OUT}/recruited.blast.tsv" \
#   --sample-fastq "${OUT}/trimmed.fq.gz" \
#   --sample-total-reads 126064 \
#   --bg-blast work/A3/recruited.blast.tsv \
#   --bg-total-reads 44508797 \
#   --ref-map refs/panel_inventory.tsv \
#   --contaminant-species Lynx_rufus \
#   --out "${OUT}/five_criteria_poisson.tsv"
