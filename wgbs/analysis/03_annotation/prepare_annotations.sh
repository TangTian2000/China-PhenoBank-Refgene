#!/usr/bin/env bash
set -euo pipefail
input=$(cd "${1:?Supply the source annotation directory}" && pwd)
mkdir -p "${2:?Supply a BED output directory}"
cd "$2"
# ==========================================================
# GENCODE: Gene body
# ==========================================================

gzip -dc "$input/gencode.v50.annotation.gtf.gz" |
awk -F '\t' '
BEGIN {OFS="\t"}
$3=="gene" &&
$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ {
    print $1, $4-1, $5
}' > genes.hg38.bed

# ==========================================================
# GENCODE: Gene-based promoter
# upstream 2kb and downstream 500bp relative to TSS
# ==========================================================

gzip -dc "$input/gencode.v50.annotation.gtf.gz" |
awk -F '\t' '
BEGIN {OFS="\t"}
$3=="gene" &&
$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ {
    if ($7 == "+") {
        s = $4 - 2000
        e = $4 + 500
    } else if ($7 == "-") {
        s = $5 - 500
        e = $5 + 2000
    } else {
        next
    }
    if (s < 1) s = 1
    print $1, s-1, e
}' > promoters.hg38.bed

# ==========================================================
# ENCODE enhancer-like cCREs
# ==========================================================

awk '
BEGIN {OFS="\t"}
$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ {
    print $1, $2, $3
}' "$input/GRCh38-cCREs.ELS.bed" > enhancers.hg38.bed

# ==========================================================
# UCSC CpG islands
# UCSC table: bin, chrom, chromStart, chromEnd, ...
# ==========================================================

gzip -dc "$input/cpgIslandExt.txt.gz" |
awk -F '\t' '
BEGIN {OFS="\t"}
$2 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ {
    print $2, $3, $4
}' > cpg_islands.hg38.bed

echo "Annotation preparation completed."

wc -l \
    genes.hg38.bed \
    promoters.hg38.bed \
    enhancers.hg38.bed \
    cpg_islands.hg38.bed
