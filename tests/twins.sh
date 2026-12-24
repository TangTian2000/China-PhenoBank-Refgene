#!/usr/bin/env bash
set -euo pipefail
source quartet/twins.sh
work=$(mktemp -d)
trap 'rm -f "$work/a" "$work/b"; rmdir "$work"' EXIT
printf '1\t1\tA\tG\t1|0\n1\t1\tA\tG\t0/1\n1\t2\tA\tC\t1/1\n1\t3\tT\tG\t0/0\n1\t4\tA\tG\t./.\n1\t5\tT\tC\t1/1\n' |
  normalize_calls > "$work/a"
printf '1\t1\tA\tG\t0/1\n1\t2\tA\tC\t0/1\n1\t3\tT\tG\t1|1\n' |
  normalize_calls > "$work/b"
got=$(summarize_pair test "$work/a" "$work/b")
[[ "$got" == $'test\tPASS_DP20_GQ30\t3\t3\t2\t1\t1\t4\t1\t1\t0.500000\t0.250000' ]]
if printf '1\t1\tA\tG\t0/1\n1\t1\tA\tG\t1/1\n' | normalize_calls >/dev/null 2>&1; then
  echo "A conflicting duplicate was accepted" >&2
  exit 1
fi
echo "Twin count checks passed."

