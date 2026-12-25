#!/bin/bash
source "${FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc}" > /dev/null 2>&1 || true
set -e
NP=${NP:-2}
cd "${1:?case folder}"
COLD=${2:?end of the stage without combustion in s}
END=${3:?end time in s}
WRITE=${4:?time between two saved states in s}
dict() { printf 'FoamFile{version 2.0;format ascii;class dictionary;object %s;}\n' "$1"; }
{ dict decomposeParDict; printf 'numberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n ( %s 1 1 ); delta 0.001; }\n' "$NP" "$NP"; } > system/decomposeParDict
decomposePar > log.decomp 2>&1
solve() { mpirun --allow-run-as-root -np "$NP" rhoReactingFoam -parallel > "$1" 2>&1; }
cp constant/combustionProperties constant/combustionProperties.react
{ dict combustionProperties; echo 'combustionModel none;'; } > constant/combustionProperties
[ -f constant/fvOptions ] && sed -i 's/active yes/active no/' constant/fvOptions
sed -i "s/endTime [^;]*;/endTime $COLD;/; s/writeInterval [^;]*;/writeInterval $COLD;/" system/controlDict
solve log.cold
cp constant/combustionProperties.react constant/combustionProperties
[ -f constant/fvOptions ] && sed -i 's/active no/active yes/' constant/fvOptions
sed -i "s/startFrom [^;]*;/startFrom latestTime;/; s/endTime [^;]*;/endTime $END;/; s/writeInterval [^;]*;/writeInterval $WRITE;/" system/controlDict
solve log.run
reconstructPar -newTimes > log.recon 2>&1
