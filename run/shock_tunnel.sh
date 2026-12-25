#!/bin/bash
source "${FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc}" > /dev/null 2>&1 || true
set -e
ROOT="$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)"
cd "$ROOT/shock_tunnel"
SIDE=${1:-HC}
MACH=${2:-9}
COLD=${3:-6e-4}
END=${4:-1.4e-3}
NAME=${SIDE}_M$MACH
mkdir -p runs cases out
python3 setup_uq.py "$SIDE" "$MACH"
( cd "runs/$NAME" && blockMesh > log.block 2>&1 && checkMesh > log.check 2>&1 )
"$ROOT/run/two_stages.sh" "runs/$NAME" "$COLD" "$END" 2e-4
python3 post_uq.py "$NAME"
