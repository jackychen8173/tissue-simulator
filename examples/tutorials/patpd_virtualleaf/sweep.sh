#!/bin/bash
# Run the simulation once per value of one setting.
#
# Usage:   bash sweep.sh <name> <setting>=<v1>,<v2>,... [other_setting=value ...]
# Examples:
#   bash sweep.sh decay aux1decay=0.5,0.1,0.05,0.01
#   bash sweep.sh alpha van3prod=1e-4,1e-3,1e-2 aux1decay=0.05
#
# Runs one after another into results/<name>_<setting>-<value>/ (see run.sh).
# Add -j to run them all at the same time (uses one CPU core and ~100 MB each):
#   bash sweep.sh -j decay aux1decay=0.5,0.1,0.05,0.01
# Only one setting can be swept per call, and list settings (zone_z) can't be swept.

set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

PARALLEL=0
if [ "${1:-}" = "-j" ]; then PARALLEL=1; shift; fi
if [ $# -lt 2 ] || [[ "$2" != *=*,* ]]; then
    sed -n '2,13p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
fi
NAME="$1"; SWEEP="$2"; shift 2
KEY="${SWEEP%%=*}"
IFS=',' read -r -a VALUES <<< "${SWEEP#*=}"

# Check every value before starting any run.
for v in "${VALUES[@]}"; do
    python3 "$SCRIPT_DIR/generate_patpd.py" --show "$KEY=$v" "$@" > /dev/null || exit 1
done

FAILED=()
PIDS=()
for v in "${VALUES[@]}"; do
    RUN="${NAME}_${KEY##*.}-${v}"
    if [ $PARALLEL -eq 1 ]; then
        bash "$SCRIPT_DIR/run.sh" "$RUN" "$KEY=$v" "$@" > /dev/null 2>&1 &
        PIDS+=("$!:$RUN")
        echo "started $RUN"
    else
        echo; echo "##### $RUN"
        bash "$SCRIPT_DIR/run.sh" "$RUN" "$KEY=$v" "$@" || FAILED+=("$RUN")
    fi
done
for p in "${PIDS[@]:-}"; do
    [ -z "$p" ] && continue
    wait "${p%%:*}" || FAILED+=("${p#*:}")
done

echo
if [ ${#FAILED[@]} -eq 0 ]; then
    echo "All ${#VALUES[@]} runs finished. Results are in results/${NAME}_${KEY##*.}-*/"
else
    echo "Failed: ${FAILED[*]} (see run.log in each folder)" >&2
    exit 1
fi
