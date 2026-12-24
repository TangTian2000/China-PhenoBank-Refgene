#!/usr/bin/env bash
# Portable adaptation of the Quartet WGS jobs. No scheduler or installation steps.
set -euo pipefail
umask 077
if [[ $# != 7 ]]; then
  echo "Usage: bash benchmark.sh VCF SAMPLE_LIST GRCh38_FASTA TRUTH_DIR BED SDF NEW_OUTPUT" >&2
  exit 2
fi
source "$(dirname "$0")/twins.sh"
input=$1
samples=$2
ref=$3
truth_dir=$4
bed=$5
sdf=$6
out=$7
for path in "$input" "$samples" "$ref" "$ref.fai" "$bed" "$sdf"; do
  [[ -e "$path" ]] || { echo "Missing $path" >&2; exit 1; }
done
for role in 5 6 7 8; do
  [[ -s "$truth_dir/LCL$role.high.confidence.calls.vcf.gz" ]] || exit 1
done
awk '!/^Quartet_(D5|D6|F7|M8)_[A-Za-z0-9_.-]+$/ || seen[$0]++ {bad=1}
     {n[substr($0,9,2)]++}
     END {exit (bad || NR!=47 || n["D5"]!=12 || n["D6"]!=12 || n["F7"]!=11 || n["M8"]!=12)}' "$samples"
mkdir -- "$out"
mkdir "$out/b" "$out/c" "$out/c/mendelian" "$out/work"
work="$out/work"
joint="$work/joint.vcf.gz"
# Select the reference materials, split multiallelic sites, then normalize against GRCh38.
bcftools view -S "$samples" -Ou "$input" |
  bcftools norm -m -any -Ou |
  bcftools norm -f "$ref" -c e -m -any -Ou |
  bcftools sort -Oz -o "$joint"
bcftools index -t "$joint"
for role in D5 D6 F7 M8; do
  awk -v role="$role" 'substr($0,9,2)==role' "$samples" > "$work/$role"
done
while read -r child; do
  while read -r father; do
    while read -r mother; do
      printf 'Q\t%s\t%s\t%s\t2\n' "$child" "$father" "$mother"
    done < "$work/M8"
  done < "$work/F7"
done < <(cat "$work/D5" "$work/D6") > "$work/trios.ped"
[[ $(wc -l < "$work/trios.ped") -eq 3168 ]]
bcftools +mendelian2 "$joint" -P "$work/trios.ped" --rules GRCh38 -m c \
  -o "$out/c/mendelian/mendelian_counts.txt"
while read -r id || [[ -n "$id" ]]; do
  query="$work/$id.vcf.gz"
  bcftools view -s "$id" -Oz -o "$query" "$joint"
  bcftools index -t "$query"
  case "$id" in
    Quartet_D5_*) truth=LCL5 ;;
    Quartet_D6_*) truth=LCL6 ;;
    Quartet_F7_*) truth=LCL7 ;;
    Quartet_M8_*) truth=LCL8 ;;
  esac
  if [[ $truth == LCL5 || $truth == LCL6 ]]; then
    bcftools view -f PASS -m2 -M2 -v snps,indels -i 'FMT/DP>=20 & FMT/GQ>=30' -Ou "$query" |
      bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' |
      normalize_calls > "$work/$id.calls"
  fi
  hap.py "$truth_dir/$truth.high.confidence.calls.vcf.gz" "$query" \
    -r "$ref" -T "$bed" -o "$out/b/$id" --engine vcfeval \
    --engine-vcfeval-template "$sdf" --threads "${THREADS:-8}" --no-fixchr
  [[ -s "$out/b/$id.summary.csv" ]]
done < "$samples"
{
  printf '%s\n' $'Sample_Pair\tFilter\tN_D5\tN_D6\tTotal_Common\tOnly_D5\tOnly_D6\tTotal_Union\tGT_Match\tGT_Mismatch\tCommon_GT_Concordance\tUnion_GT_Reproducibility'
  while read -r d5; do
    while read -r d6; do
      summarize_pair "${d5}__VS__${d6}" "$work/$d5.calls" "$work/$d6.calls"
    done < "$work/D6"
  done < "$work/D5"
} > "$out/c/twins_concordance_variants.txt"
[[ $(wc -l < "$out/c/twins_concordance_variants.txt") -eq 145 ]]
