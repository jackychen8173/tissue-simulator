#!/bin/bash
# Usage:  bash run.sh <results_folder_name>
# Example: bash run.sh vl_params_t3000
#
# Regenerates the input files, runs the simulator, then copies the vtk output and
# the generator script into results/<name>/ so every run is self-documented.

set -e
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$SCRIPT_DIR"

if [ -z "$1" ]; then
    echo "Usage: bash run.sh <results_folder_name>"
    exit 1
fi

RESULTS="results/$1"

echo "=== Regenerating input files ==="
python3 generate_patpd.py

echo "=== Running simulator ==="
rm -rf vtk
mkdir -p vtk
../../../bin/simulator patpd_leaf.model patpd_leaf.init patpd_leaf.solver

echo "=== Saving results to $RESULTS ==="
mkdir -p "$RESULTS"
cp vtk/*.vtu vtk/tissue.pvd "$RESULTS/"
cp generate_patpd.py "$RESULTS/generate_patpd.py.snapshot"
cp patpd_leaf.model patpd_leaf.solver "$RESULTS/"

echo "=== Done. Results saved to $RESULTS ==="
echo "    Open $RESULTS/tissue.pvd in ParaView."
