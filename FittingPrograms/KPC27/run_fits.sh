#!/bin/bash
# Runs DY_only_fit.py once per INI file, one after another (never in parallel).
# Each run gets its own call log (Logs/DY_only_calls_<stamp>_<tag>.csv)
# and its own terminal output (Logs/DY_only_out_<stamp>_<tag>.txt).
# DY_only_fit.py itself is not modified: a copy per INI is made at the start,
# so later edits of DY_only_fit.py do not affect the queued runs.
# A failed run does not stop the queue; a hanging run is killed after 2 hours.
#
# Start (survives closing the terminal / logging out):
#   cd /data/arTeMiDe_Repository/Cerynia/FittingPrograms/KPC27 && nohup bash run_fits.sh > Logs/run_fits.out 2>&1 &
# Progress:
#   cat Logs/run_fits.out

cd "$(dirname "$(readlink -f "$0")")" || exit 1

### INI files (in INI/) to run, one fit each
INIS=(
  "ART25_DY_KPC.atmde"      # reference: MSHT20_REP, large-x on, symmetric start
  "ART25_DY_KPC_1.atmde"    # large-x resummation off (MSHT20_REP)
  "ART25_DY_KPC_2.atmde"    # MSHT20qed_nnlo
  "ART25_DY_KPC_3.atmde"    # NNPDF40_nnlo_as_01180_1000
  "ART25_DY_KPC_4.atmde"    # MSHT20xNNPDF40_NNLO
  "ART25_DY_KPC_5.atmde"    # CT18NNLO
  "ART25_DY_KPC_6.atmde"    # HERAPDF20_NNLO_REP
)

MAIN=DY_only_fit.py
TIMELIMIT=2h
STAMP=$(date +%Y%m%d_%H%M)

# 1) make all copies first (and check them) before running anything
for ini in "${INIS[@]}"; do
  [ -f "INI/$ini" ] || { echo "missing INI/$ini"; exit 1; }
  tag=$(basename "$ini" .atmde | tr ' ()' '___')
  run="_run_${STAMP}_${tag}.py"
  sed -e "s|^harpy.initialize(path_to_constants)|harpy.initialize(THIS_DIR+\"/INI/$ini\")|" \
      -e "s|^logFile=.*|logFile=THIS_DIR+\"/Logs/DY_only_calls_${STAMP}_${tag}.csv\"|" \
      "$MAIN" > "$run"
  if ! grep -qF "/INI/$ini\")" "$run" || ! grep -qF "calls_${STAMP}_${tag}.csv" "$run"; then
    echo "substitution failed for $ini"; exit 1
  fi
done

# 2) run them one by one
for ini in "${INIS[@]}"; do
  tag=$(basename "$ini" .atmde | tr ' ()' '___')
  run="_run_${STAMP}_${tag}.py"
  out="Logs/DY_only_out_${STAMP}_${tag}.txt"
  echo "=== $(date '+%F %T') start $ini -> $out"
  ### absolute path: THIS_DIR in the script comes from __file__
  timeout "$TIMELIMIT" python3 -u "$PWD/$run" > "$out" 2>&1
  rc=$?
  [ $rc -eq 124 ] && echo "    time limit $TIMELIMIT reached, run killed"
  echo "=== $(date '+%F %T') end   $ini (exit code $rc)"
  mv "$run" Logs/          # keep the exact script that was run
done
echo "=== all done $(date '+%F %T')"
