#!/usr/bin/env bash
# Stage e24 (activity panel): what predicted effects carry beyond predicted activity, in the enriched pairs of the panel.
# The stage has its own runner and is not part of run_all.sh.
#
#   bash run_e24.sh            # everything, in order
#   bash run_e24.sh fit        # only the S-LDSC fits (K pieces side by side; safe to start again)
#   bash run_e24.sh tests      # only the steps after the fits
#   K=4 bash run_e24.sh        # number of pieces (default 8)
#
# Data root: AGA_DATA (config.py). Fits are written to $AGA_DATA/exp3y/runs, logs of the pieces to $AGA_DATA/exp3y/logs.
set -u
cd "$(dirname "$0")/experiments/e24_activity_panel/scripts"
export PYTHONIOENCODING=utf-8
export AGA_DATA="${AGA_DATA:-D:/AD_GWAS_Atlas_data}"
AGA_DATA_POSIX="${AGA_DATA_POSIX:-$(printf '%s' "$AGA_DATA" | sed -E 's#^([A-Za-z]):#/\L\1#')}"
P="python -I -X utf8 -W ignore -u"; K="${K:-8}"; WHAT="${1:-all}"; LG="$AGA_DATA_POSIX/exp3y/logs"; mkdir -p "$LG"
fits() {
  local k pids=""
  for ((k = 0; k < K; k++)); do $P y02_fit.py fit all "$k" "$K" > "$LG/y02_fit_all_${k}of${K}.log" 2>&1 & pids+="$! "; done
  local bad=0; for p in $pids; do wait "$p" || bad=1; done; return $bad
}
if [[ "$WHAT" == all ]]; then
  $P y01_inventory.py || exit 1
  $P y02_fit.py check || exit 1
  $P y02_fit.py prep || exit 1
  $P y04_tests.py check || exit 1
fi
if [[ "$WHAT" == all || "$WHAT" == fit ]]; then fits || { echo "a piece of the fits failed: see $LG"; exit 1; }; $P y02_fit.py jobs; fi
if [[ "$WHAT" == all || "$WHAT" == tests ]]; then
  $P y03_values.py || exit 1
  $P y04_tests.py main || exit 1
  $P y05_summary.py || exit 1
fi
