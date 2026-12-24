#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
if [[ $# -lt 2 || $# -gt 3 ]]; then
  echo "Usage: bash run.sh TABLES OUTPUT [PAIRED_QC_TSV]" >&2
  exit 2
fi
project="$1"
work="$2"
mkdir -p "$work"
export XDG_CACHE_HOME="$(cd "$work" && pwd)/.cache"
mkdir -p "$XDG_CACHE_HOME"
if [[ -n "${WGBS_FONT_DIR:-}" ]]; then
  export WGBS_FONT_DIR
  export FONTCONFIG_FILE
  FONTCONFIG_FILE=$(mktemp)
  trap 'rm -f "$FONTCONFIG_FILE"' EXIT
  Rscript --vanilla -e '
    path <- normalizePath(Sys.getenv("WGBS_FONT_DIR"), mustWork = TRUE)
    path <- gsub("&", "&amp;", path, fixed = TRUE)
    path <- gsub("<", "&lt;", path, fixed = TRUE)
    cat("<fontconfig><include>/etc/fonts/fonts.conf</include><dir>", path,
        "</dir></fontconfig>", sep = "", file = Sys.getenv("FONTCONFIG_FILE"))
  '
fi
Rscript --vanilla "$here/scripts/01_prepare.R" "$project" "$work/prepared" "${@:3}"
Rscript --vanilla "$here/scripts/02_plot.R" "$work/prepared" "$work/landscape"
