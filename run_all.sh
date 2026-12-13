#!/usr/bin/env bash
# Reproduce every result and figure of the project from scratch.
#
#   ./run_all.sh            build, run step 1, make the figures
#
# Output goes to results/ (ParaView files, CSV tables) and docs/figures/
# (PNG figures).
set -euo pipefail
cd "$(dirname "$0")"

echo "== Building"
mkdir -p build
(cd build && cmake .. -DCMAKE_BUILD_TYPE=Release > /dev/null && make -j2)

run() { echo "-- $1 $2"; "./build/$1" "$2"; }

echo "== Step 1: linear swelling"
S=step-01-linear-diffusion
run $S/step-01 $S/params/run-1d.prm
run $S/step-01 $S/params/run-2d.prm
run $S/step-01 $S/params/convergence-space-Q1.prm
run $S/step-01 $S/params/convergence-space-Q2.prm
run $S/step-01 $S/params/convergence-time.prm

echo "== Figures"
python3 scripts/make_figures.py
echo "Done. Open results/step-01/*.pvd in ParaView; figures are in docs/figures/."
