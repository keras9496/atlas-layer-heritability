#!/usr/bin/env bash
# Stage e26 (tissue specificity and the range of the activity control): characterises the 12-group x 3-layer map.
# The stage has its own runner and is not part of run_all.sh.
#
#   bash run_e26.sh            # everything, in order
#   bash run_e26.sh annot      # the specific/intermediate/shared classes and the mid-to-low activity bins, and their LD scores
#   bash run_e26.sh fit        # only the S-LDSC fits (K pieces side by side; safe to start again)
#   bash run_e26.sh tests      # only the steps after the fits
#   K=8 bash run_e26.sh        # number of pieces (default 12)
#
# Data root: AGA_DATA (config.py). Annotations and fits are written to $AGA_DATA/exp4a, logs of the pieces to $AGA_DATA/exp4a/logs.
set -u
cd "$(dirname "$0")/experiments/e26_tissue_specificity/scripts"
export PYTHONIOENCODING=utf-8
export AGA_DATA="${AGA_DATA:-D:/AD_GWAS_Atlas_data}"
AGA_DATA_POSIX="${AGA_DATA_POSIX:-$(printf '%s' "$AGA_DATA" | sed -E 's#^([A-Za-z]):#/\L\1#')}"
P="python -I -X utf8 -W ignore -u"; K="${K:-12}"; WHAT="${1:-all}"; LG="$AGA_DATA_POSIX/exp4a/logs"; mkdir -p "$LG"
pieces() {  # pieces <label> <n> <script and arguments...>: runs "<script...> k n" for k = 0..n-1 side by side
  local label="$1" n="$2" k pids="" bad=0; shift 2
  for ((k = 0; k < n; k++)); do $P "$@" "$k" "$n" > "$LG/${label}_${k}of${n}.log" 2>&1 & pids+="$! "; done
  for p in $pids; do wait "$p" || bad=1; done; return $bad
}
if [[ "$WHAT" == all || "$WHAT" == annot ]]; then
  $P a01_annot.py check || exit 1
  pieces a01_main 8 a01_annot.py main || { echo "a piece of the LD scores failed: see $LG"; exit 1; }
  $P a01_annot.py props || exit 1
fi
if [[ "$WHAT" == all ]]; then
  $P a02_inventory.py || exit 1
  $P a03_fit.py check || exit 1
  $P a03_fit.py prep || exit 1
fi
if [[ "$WHAT" == all || "$WHAT" == fit ]]; then pieces a03_fit_all "$K" a03_fit.py fit all || { echo "a piece of the fits failed: see $LG"; exit 1; }; $P a03_fit.py jobs; fi
if [[ "$WHAT" == all || "$WHAT" == tests ]]; then
  pieces a04_gmat 8 a04_values.py gmat || { echo "a piece of the overlap matrices failed: see $LG"; exit 1; }
  $P a04_values.py main || exit 1
  $P a05_characterize.py check || exit 1
  $P a05_characterize.py main || exit 1
fi
