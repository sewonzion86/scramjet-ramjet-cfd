#!/bin/bash
source "${FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc}" > /dev/null 2>&1 || true
set -e
ROOT="$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)"
cd "$ROOT/strut_engine"
NAME=${1:-scram_full}
FACTOR=${2:-0.5}
case $NAME in
  scram_full) ENGINE="scram 5 1.0 25" ;;
  scram_quarter) ENGINE="scram 5 0.25 25" ;;
  ram4_full) ENGINE="ram 4 1.0 15" ;;
  ram4_quarter) ENGINE="ram 4 0.25 15" ;;
  ram2_full) ENGINE="ram 2 1.0 15" ;;
  ram2_quarter) ENGINE="ram 2 0.25 15" ;;
  *) echo "scram_full, scram_quarter, ram4_full, ram4_quarter, ram2_full or ram2_quarter"; exit 1 ;;
esac
mkdir -p runs out
read -r COLD END WRITE < <(python3 write_case.py "$NAME" $ENGINE "$FACTOR")
( cd "runs/$NAME" && blockMesh > log.block 2>&1 && checkMesh > log.check 2>&1 && topoSet > log.topo 2>&1 )
"$ROOT/run/two_stages.sh" "runs/$NAME" "$COLD" "$END" "$WRITE"
python3 post.py "$NAME" > "out/$NAME.log"
python3 exit.py "$NAME" >> "out/$NAME.log"
