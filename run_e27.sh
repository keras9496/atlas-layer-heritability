#!/usr/bin/env bash
# Stage e27 (external replication): fits the tissue-group, layer and class models to external GWAS and tests R1-R3.
# The stage has its own runner and is not part of run_all.sh. Download, munge and QC (b00, b01) are run by hand beforehand.
#
#   bash run_e27.sh check              # reproduces existing panel fits and values with this stage's code (no external GWAS)
#   bash run_e27.sh fix <document>     # records the SHA-256 and time of the document that states R1-R3 and their criteria; refuses if any external fit other than baseline exists
#   bash run_e27.sh fit                # fit1 -> select -> fit2 (K pieces side by side; safe to start again)
#   bash run_e27.sh test               # values and R1-R3
#   bash run_e27.sh loo                # the pooled statistics of R1 and R3a with one GWAS left out at a time (no new fit)
#   K=10 bash run_e27.sh fit           # number of pieces (default 14)
#
# Data root: AGA_DATA (config.py). Fits are written to $AGA_DATA/exp4b/runs, logs of the pieces to $AGA_DATA/exp4b/logs.
set -u
cd "$(dirname "$0")/experiments/e27_external_replication/scripts"
export PYTHONIOENCODING=utf-8 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1   # one BLAS thread per piece: the pieces themselves fill the cores
export AGA_DATA="${AGA_DATA:-D:/AD_GWAS_Atlas_data}"
AGA_DATA_POSIX="${AGA_DATA_POSIX:-$(printf '%s' "$AGA_DATA" | sed -E 's#^([A-Za-z]):#/\L\1#')}"
P="python -I -X utf8 -W ignore -u"; K="${K:-14}"; WHAT="${1:-}"; LG="$AGA_DATA_POSIX/exp4b/logs"; mkdir -p "$LG"
pieces() {  # pieces <label> <n> <script and arguments...>: runs "<script...> k n" for k = 0..n-1 side by side
  local label="$1" n="$2" k pids="" bad=0; shift 2
  for ((k = 0; k < n; k++)); do $P "$@" "$k" "$n" > "$LG/${label}_${k}of${n}.log" 2>&1 & pids+="$! "; done
  for p in $pids; do wait "$p" || bad=1; done; return $bad
}
case "$WHAT" in
  check) $P b02_fit_test.py check || exit 1 ;;
  fix)   $P b02_fit_test.py fix "$2" || exit 1 ;;
  fit)   pieces b02_fit1 "$K" b02_fit_test.py fit1 || { echo "a piece of fit1 failed: see $LG"; exit 1; }
         $P b02_fit_test.py select || exit 1
         pieces b02_fit2 "$K" b02_fit_test.py fit2 || { echo "a piece of fit2 failed: see $LG"; exit 1; } ;;
  test)  $P b02_fit_test.py test || exit 1 ;;
  loo)   $P b03_leave_one_out.py || exit 1 ;;
  *)     echo "usage: bash run_e27.sh check | fix <document> | fit | test | loo"; exit 2 ;;
esac
