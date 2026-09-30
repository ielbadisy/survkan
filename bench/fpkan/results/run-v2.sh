#!/bin/bash
cd "$(dirname "$0")/.."
{ date; RUN=sim Rscript sim-run.R; echo "SIM EXIT $?"; date
  RUN=real Rscript sim-run.R; echo "REAL EXIT $?"; date
  Rscript sim-res.R; echo "SUMMARY DONE"; } > results/run-v2.log 2>&1
