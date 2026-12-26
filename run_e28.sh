#!/usr/bin/env bash
# Stage e28 (sharing classes and predicted effect size): splits the specific/intermediate/shared classes of the DNase effect
# annotation by effect size and re-estimates the class contrasts within each half. Exploratory analysis.
# The stage has its own runner and is not part of run_all.sh.
#
#   bash run_e28.sh            # everything, in order
#   bash run_e28.sh describe   # effect size by class (no fits)
#   bash run_e28.sh annot      # the six class-by-size cells and their LD scores
#   bash run_e28.sh fit        # only the S-LDSC fits (K pieces side by side; safe to start again)
#   bash run_e28.sh tests      # only the steps after the fits
#   K=8 bash run_e28.sh        # number of pieces (default 14)
#
# Data root: AGA_DATA (config.py). Annotations and fits are written to $AGA_DATA/exp4c, logs of the pieces to $AGA_DATA/exp4c/logs.
set -u
cd "$(dirname "$0")/experiments/e28_sharing_magnitude/scripts"
export PYTHONIOENCODING=utf-8
export AGA_DATA="${AGA_DATA:-D:/AD_GWAS_Atlas_data}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
AGA_DATA_POSIX="${AGA_DATA_POSIX:-$(printf '%s' "$AGA_DATA" | sed -E 's#^([A-Za-z]):#/\L\1#')}"
P="python -I -X utf8 -W ignore -u"; K="${K:-14}"; WHAT="${1:-all}"; LG="$AGA_DATA_POSIX/exp4c/logs"; mkdir -p "$LG"
pieces() {  # pieces <label> <n> <script and arguments...>: runs "<script...> k n" for k = 0..n-1 side by side
  local label="$1" n="$2" k pids="" bad=0; shift 2
  for ((k = 0; k < n; k++)); do $P "$@" "$k" "$n" > "$LG/${label}_${k}of${n}.log" 2>&1 & pids+="$! "; done
  for p in $pids; do wait "$p" || bad=1; done; return $bad
}
if [[ "$WHAT" == all || "$WHAT" == describe ]]; then
  $P c01_effect_by_class.py score || exit 1
  $P c01_effect_by_class.py table || exit 1
fi
if [[ "$WHAT" == all || "$WHAT" == annot ]]; then
  $P c02_annot.py check || exit 1
  pieces c02_main 8 c02_annot.py main || { echo "a piece of the LD scores failed: see $LG"; exit 1; }
  pieces c04_gmat 8 c04_values.py gmat || { echo "a piece of the overlap matrices failed: see $LG"; exit 1; }
fi
if [[ "$WHAT" == all || "$WHAT" == fit ]]; then
  $P c03_fit.py check || exit 1
  pieces c03_fit "$K" c03_fit.py fit all || { echo "a piece of the fits failed: see $LG"; exit 1; }
  $P c03_fit.py jobs || exit 1
fi
if [[ "$WHAT" == all || "$WHAT" == tests ]]; then
  $P c04_values.py main || exit 1
  $P c05_tests.py || exit 1
fi
