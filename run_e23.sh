#!/usr/bin/env bash
# Stage e23 (stromal checks): the balance of the stromal annotation in other annotation constructions.
# The stage has its own runner and is not part of run_all.sh.
#
#   bash run_e23.sh            # everything, in order
#   bash run_e23.sh fit        # only the S-LDSC fits (K pieces side by side; safe to start again)
#   bash run_e23.sh tests      # only the steps after the fits
#   K=4 bash run_e23.sh        # number of pieces (default 8)
#
# Data root: AGA_DATA (config.py). Fits are written to $AGA_DATA/exp3x/runs, logs of the pieces to $AGA_DATA/exp3x/logs.
set -u
cd "$(dirname "$0")/experiments/e23_stromal_checks/scripts"
export PYTHONIOENCODING=utf-8
export AGA_DATA="${AGA_DATA:-D:/AD_GWAS_Atlas_data}"
AGA_DATA_POSIX="${AGA_DATA_POSIX:-$(printf '%s' "$AGA_DATA" | sed -E 's#^([A-Za-z]):#/\L\1#')}"
P="python -I -X utf8 -W ignore -u"; K="${K:-8}"; WHAT="${1:-all}"; LG="$AGA_DATA_POSIX/exp3x/logs"; mkdir -p "$LG"
fits() {
  local k pids=""
  for ((k = 0; k < K; k++)); do $P x02_fit.py fit all "$k" "$K" > "$LG/x02_fit_all_${k}of${K}.log" 2>&1 & pids+="$! "; done
  local bad=0; for p in $pids; do wait "$p" || bad=1; done; return $bad
}
if [[ "$WHAT" == all ]]; then
  $P x01_inventory.py || exit 1
  $P x02_fit.py check || exit 1
  $P x02_fit.py prep || exit 1
fi
if [[ "$WHAT" == all || "$WHAT" == fit ]]; then fits || { echo "a piece of the fits failed: see $LG"; exit 1; }; $P x02_fit.py jobs; fi
if [[ "$WHAT" == all || "$WHAT" == tests ]]; then
  $P x03_balance.py || exit 1
  $P x04_tests.py check || exit 1
  $P x04_tests.py main || exit 1
  $P x05_summary.py || exit 1
fi
