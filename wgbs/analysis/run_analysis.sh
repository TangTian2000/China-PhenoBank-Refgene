#!/usr/bin/env bash
# QC_code workflow. This script ends at tabular analysis outputs.
set -euo pipefail
umask 077
if [[ $# != 2 ]]; then
  echo 'Usage: bash run_analysis.sh INPUT_DIR NEW_OUTPUT_DIR' >&2
  exit 2
fi
s=$(cd "$(dirname "$0")" && pwd)
export WGBS_INPUT
WGBS_INPUT=$(cd "$1" && pwd)
a="$WGBS_INPUT/annotations"
mkdir -- "$2"
out=$(cd "$2" && pwd)

echo "01_statistics"
Rscript --vanilla "$s/01_statistics/WGBS_batch_QC.R" "$WGBS_INPUT/raw_data" "$out/QC_results"

echo "02_quality_control"
Rscript --vanilla "$s/02_quality_control/postQC_summary.R" "$out"
Rscript --vanilla "$s/02_quality_control/coverage_and_completeness.R" "$out"
Rscript --vanilla "$s/02_quality_control/site_statistics.R" "$out"
Rscript --vanilla "$s/02_quality_control/methylation_summary.R" "$out"

echo "03_annotation"
bash "$s/03_annotation/prepare_annotations.sh" "$a" "$out/annotations"
Rscript --vanilla "$s/03_annotation/functional_coverage.R" "$out"

echo "04_array_comparison"
if [[ -f "$a/arrays/450K.hg38.tsv" && -f "$a/arrays/EPICv2.hg38.tsv" ]]; then
  mkdir -p "$out/annotations/arrays"
  cp "$a/arrays/450K.hg38.tsv" "$a/arrays/EPICv2.hg38.tsv" "$out/annotations/arrays/"
else
  Rscript --vanilla "$s/04_array_comparison/export_array_hg38.R" "$out/annotations/arrays" "$a/hg19ToHg38.over.chain"
fi
Rscript --vanilla "$s/04_array_comparison/compare_arrays.R" all "$out"
echo "Analysis tables: $out/tables"
