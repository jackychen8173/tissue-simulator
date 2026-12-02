#!/bin/bash
# Writes cells.pvd and walls.pvd in each run folder given, listing every
# VTK_cells/VTK_walls frame (tissue.pvd from the simulator leaves out the last one).
# Each opens in ParaView as one item with every time step, so Play runs straight
# through and cells and walls can be coloured separately.
#
# Usage:   bash split_pvd.sh results/<name> [results/<name2> ...]
set -euo pipefail
for dir in "$@"; do
    for label in cells walls; do
        frames=$(cd "$dir" && ls VTK_${label}[0-9]*.vtu 2>/dev/null | sort) || true
        [ -n "$frames" ] || { echo "No VTK_${label} frames in $dir, skipped" >&2; continue; }
        {
            echo '<?xml version="1.0"?>'
            echo '<VTKFile type="Collection" version="0.1">'
            echo '<Collection>'
            for f in $frames; do
                num="${f//[!0-9]/}"            # VTK_cells000149.vtu -> 000149
                t=$((10#$num))                 # -> 149
                echo "<DataSet timestep=\"$t\" file=\"$f\"/>"
            done
            echo '</Collection>'
            echo '</VTKFile>'
        } > "$dir/$label.pvd"
    done
done
