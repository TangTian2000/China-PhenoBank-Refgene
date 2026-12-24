#!/usr/bin/env bash
# Adapted from the contributor's genotype filtering and annotation command notes.
set -euo pipefail
umask 077
if [[ $# != 5 ]]; then
  echo "Usage: bash prepare_variants.sh VCF EXCLUSION_LIST HG38_FASTA HUMANDB NEW_OUTPUT" >&2
  exit 2
fi
input=$1
exclude=$2
ref=$3
db=$4
out=$5
mkdir -- "$out"
bcftools view -S "^$exclude" "$input" --threads 8 -Oz -o "$out/cohort.vcf.gz"
bcftools stats -f PASS "$out/cohort.vcf.gz" > "$out/pass.stats"
bcftools view -f PASS -m2 -M2 -Oz -o "$out/biallelic.vcf.gz" "$out/cohort.vcf.gz"
bcftools view -f PASS -m3 -Oz -o "$out/multiallelic.vcf.gz" "$out/cohort.vcf.gz"
bcftools norm -m -both -f "$ref" -Oz -o "$out/split.vcf.gz" "$out/multiallelic.vcf.gz"
# The supplied workflow used the original biallelic branch for the following steps.
bcftools annotate --set-id '%CHROM\_%POS\_%REF\_%ALT' "$out/biallelic.vcf.gz" \
  --threads 8 -Oz -o "$out/identified.vcf.gz"
plink --vcf "$out/identified.vcf.gz" --freq --out "$out/freq"
bcftools view -G "$out/identified.vcf.gz" --threads 8 -Oz -o "$out/sites.vcf.gz"
for protocol in dbnsfp42a clinvar_20260829 refGene; do
  operation=f
  if [[ $protocol == refGene ]]; then operation=g; fi
  table_annovar.pl "$out/sites.vcf.gz" "$db" -buildver hg38 -out "$out/$protocol" \
    -remove -protocol "$protocol" -operation "$operation" -nastring . -thread 6 -vcfinput
done

