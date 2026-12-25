#!/bin/bash
source "${FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc}" > /dev/null 2>&1 || true
set -e
ROOT="$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)"
cd "$ROOT/three_ramp_engine"
NP=${NP:-2}
KIND=${1:-full}
MORE=${2:-2.5e-3}
[ -d "runs/$KIND" ] || { echo "run ./run/three_ramp_engine.sh $KIND first"; exit 1; }
C=runs/${KIND}p
python3 mkplume.py "gen_$KIND.py" "gen_${KIND}p.py"
python3 "gen_${KIND}p.py" "${KIND}p" "$MORE"
( cd "$C" && blockMesh > log.block 2>&1 && checkMesh > log.check 2>&1 )
python3 prepare.py "$C" "$KIND"
printf 'FoamFile{version 2.0;format ascii;class dictionary;object mapFieldsDict;}\npatchMap ();\ncuttingPatches ();\n' > "$C/system/mapFieldsDict"
mapFields "runs/$KIND" -case "$C" -sourceTime latestTime > "$C/log.map" 2>&1
printf 'FoamFile{version 2.0;format ascii;class dictionary;object decomposeParDict;}\nnumberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n ( %s 1 1 ); delta 0.001; }\n' "$NP" "$NP" > "$C/system/decomposeParDict"
decomposePar -case "$C" > "$C/log.decomp" 2>&1
mpirun --allow-run-as-root -np "$NP" rhoReactingFoam -parallel -case "$C" > "$C/log.run" 2>&1
reconstructPar -latestTime -case "$C" > "$C/log.recon" 2>&1
( cd "$C" && rm -rf VTK && foamToVTK -latestTime -fields '(p T U H2 O2 H2O N2)' > log.vtk 2>&1 )
python3 post_plume.py 20 "${KIND}p"
