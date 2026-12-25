#!/bin/bash
source "${FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc}" > /dev/null 2>&1 || true
set -e
ROOT="$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)"
cd "$ROOT/three_ramp_engine"
KIND=${1:-full}
COLD=${2:-3.5e-3}
END=${3:-12e-3}
WRITE=${4:-5e-4}
mkdir -p runs out
python3 "gen_$KIND.py" "$KIND" "$END"
( cd "runs/$KIND" && blockMesh > log.block 2>&1 && checkMesh > log.check 2>&1 )
python3 prepare.py "runs/$KIND" "$KIND"
"$ROOT/run/two_stages.sh" "runs/$KIND" "$COLD" "$END" "$WRITE"
python3 post_full.py "$KIND"
