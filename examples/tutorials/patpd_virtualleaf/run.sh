#!/bin/bash
# One simulation run, in its own folder under results/.
#
# Usage:   bash run.sh <name> [setting=value ...]
# Examples:
#   bash run.sh baseline                      # params.toml as it is
#   bash run.sh slow_decay aux1decay=0.05     # change a setting for this run only
#   bash run.sh small rows=10 t_end=500       # any setting in params.toml can be changed
#
# Everything for the run goes in results/<name>/: the .init/.model/.solver files,
# params_used.toml (the exact settings), run.log, and the VTK frames with tissue.pvd
# (open that in ParaView). Each run has its own folder, so runs never overwrite each
# other and several can run at the same time.

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SIMULATOR="$SCRIPT_DIR/../../../bin/simulator"

if [ $# -lt 1 ] || [[ "$1" == *=* ]]; then
    sed -n '2,13p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
fi
NAME="$1"; shift
RUN_DIR="$SCRIPT_DIR/results/$NAME"

if [ ! -x "$SIMULATOR" ]; then
    echo "Simulator not found at $SIMULATOR. Build it first: cd src && make" >&2
    exit 1
fi
if [ -e "$RUN_DIR" ]; then
    echo "results/$NAME already exists. Pick another name or delete that folder." >&2
    exit 1
fi

echo "=== Writing input files to results/$NAME ==="
if ! python3 "$SCRIPT_DIR/generate_patpd.py" --outdir "$RUN_DIR" "$@"; then
    rm -rf "$RUN_DIR"
    exit 1
fi
cp "$SCRIPT_DIR/generate_patpd.py" "$RUN_DIR/generate_patpd.py.snapshot"

echo "=== Running simulator (log: results/$NAME/run.log) ==="
cd "$RUN_DIR"
mkdir -p vtk
START=$(date +%s)
"$SIMULATOR" patpd_leaf.model patpd_leaf.init patpd_leaf.solver > run.log 2>&1 || {
    echo "Simulator failed. Last lines of results/$NAME/run.log:" >&2
    tail -n 15 run.log >&2
    exit 1
}
mv vtk/* . && rmdir vtk
bash "$SCRIPT_DIR/split_pvd.sh" .

echo "=== Done in $(( $(date +%s) - START )) s. Open results/$NAME/cells.pvd (or walls.pvd) in ParaView. ==="
