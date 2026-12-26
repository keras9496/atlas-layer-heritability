#!/usr/bin/env bash
# Stage e25 (layer generality): does what survives the control for predicted activity depend on the layer (DNase vs CAGE effects)?
# Tested in the enriched pairs of the seven tissue groups that e24 did not use. The stage has its own runner and is not part of run_all.sh.
#
#   bash run_e25.sh            # everything, in order
#   bash run_e25.sh annot      # activity/half annotations of the seven groups and their LD scores
#   bash run_e25.sh fit        # only the S-LDSC fits (K pieces side by side; safe to start again)
#   bash run_e25.sh tests      # only the steps after the fits
#   K=4 bash run_e25.sh        # number of pieces (default 8)
#
# Data root: AGA_DATA (config.py). Annotations and fits are written to $AGA_DATA/exp3z, logs of the pieces to $AGA_DATA/exp3z/logs.
set -u
cd "$(dirname "$0")/experiments/e25_layer_generality/scripts"
export PYTHONIOENCODING=utf-8
export AGA_DATA="${AGA_DATA:-D:/AD_GWAS_Atlas_data}"
AGA_DATA_POSIX="${AGA_DATA_POSIX:-$(printf '%s' "$AGA_DATA" | sed -E 's#^([A-Za-z]):#/\L\1#')}"
P="python -I -X utf8 -W ignore -u"; K="${K:-8}"; WHAT="${1:-all}"; LG="$AGA_DATA_POSIX/exp3z/logs"; mkdir -p "$LG"
pieces() {  # pieces <label> <n> <script and arguments...>: runs "<script...> k n" for k = 0..n-1 side by side
  local label="$1" n="$2" k pids="" bad=0; shift 2
  for ((k = 0; k < n; k++)); do $P "$@" "$k" "$n" > "$LG/${label}_${k}of${n}.log" 2>&1 & pids+="$! "; done
  for p in $pids; do wait "$p" || bad=1; done; return $bad
}
if [[ "$WHAT" == all || "$WHAT" == annot ]]; then
  pieces z01_act 6 z01_annot.py act || { echo "a piece of the activity scores failed: see $LG"; exit 1; }
  $P z01_annot.py check || exit 1
  pieces z01_main "$K" z01_annot.py main || { echo "a piece of the LD scores failed: see $LG"; exit 1; }
fi
if [[ "$WHAT" == all ]]; then
  $P z02_inventory.py || exit 1
  $P z03_fit.py check || exit 1
  $P z03_fit.py prep || exit 1
  $P z05_tests.py check || exit 1
fi
if [[ "$WHAT" == all || "$WHAT" == fit ]]; then pieces z03_fit_all "$K" z03_fit.py fit all || { echo "a piece of the fits failed: see $LG"; exit 1; }; $P z03_fit.py jobs; fi
if [[ "$WHAT" == all || "$WHAT" == tests ]]; then
  $P z04_values.py || exit 1
  $P z05_tests.py main || exit 1
  $P z06_summary.py || exit 1
fi
