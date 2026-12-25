import glob
import json
import os
import re
import subprocess
import sys

import numpy as np
import pyvista as pv

FOAM = os.environ.get("FOAM_BASHRC", "/usr/share/openfoam/etc/bashrc")
DICT = "FoamFile{version 2.0;format ascii;class %s;object %s;}\n"
CELLS_ACROSS = 28
CELLS_ALONG = {"full": 301, "dual": 303}
PLUME_CELLS = 61 * (28 + 8 + 90 + 12)


def main(case, kind):
    meta = json.load(open(f"{case}/meta.json"))
    V = {k: np.array(v) for k, v in meta["V"].items()}
    subprocess.run(f"source {FOAM} > /dev/null 2>&1; cd {case}; rm -rf VTK; foamToVTK -time 0 -fields '(p)' > log.cells 2>&1; rm -rf cells; mv VTK cells",
                   shell=True, executable="/bin/bash", check=True)
    centres = pv.read(glob.glob(f"{case}/cells/*/internal.vtu")[0]).cell_centers().points[:, :2]
    n = len(centres)
    last = n - (PLUME_CELLS if "Rp" in V else 0)
    duct = np.zeros(n, bool)
    duct[last - CELLS_ACROSS * CELLS_ALONG[kind]:last] = True

    speed = np.where(duct, 0.0, 1542.8)
    text = open(f"{case}/0/U").read()
    values = "\n".join(f"({u:g} 0 0)" for u in speed)
    text = re.sub(r"internalField\s+uniform \([^)]*\);", f"internalField nonuniform List<vector>\n{n}\n(\n{values}\n);", text, count=1)
    open(f"{case}/0/U", "w").write(text)

    floor = np.radians(sum(meta["ths"]))
    cowl = floor + np.radians(3.0)
    along = lambda a: np.array([np.cos(a), np.sin(a)])
    across = lambda a: np.array([-np.sin(a), np.cos(a)])
    s, t = (centres - V["R4"]) @ along(floor), (centres - V["R4"]) @ across(floor)
    if kind == "full":
        slot, height = meta["sf0"] + 0.002, 0.02
    else:
        slot, height = meta["sf0"] + 0.001, 0.010
    pilot = duct & (s > slot + 0.003) & (s < slot + 0.05) & (t > 0) & (t < height)
    if kind == "dual":
        s, t = (centres - V["C4"]) @ along(cowl), -((centres - V["C4"]) @ across(cowl))
        slot = meta["sc0"] + 0.001
        pilot |= duct & (s > slot + 0.003) & (s < slot + 0.05) & (t > 0) & (t < 0.010)
    cells = np.where(pilot)[0]
    os.makedirs(f"{case}/constant/polyMesh/sets", exist_ok=True)
    with open(f"{case}/constant/polyMesh/sets/pilot", "w") as f:
        f.write('FoamFile{version 2.0;format ascii;class cellSet;location "constant/polyMesh/sets";object pilot;}\n')
        f.write(f"{len(cells)}\n(\n" + "\n".join(map(str, cells)) + "\n)\n")
    with open(f"{case}/constant/fvOptions", "w") as f:
        f.write(DICT % ("dictionary", "fvOptions"))
        f.write("pilot { type fixedTemperatureConstraint; active yes; selectionMode cellSet; cellSet pilot; mode uniform; temperature 1600; }\n")
    print(f"{n} cells, {duct.sum()} in the duct, {len(cells)} in the hot zone")


if __name__ == "__main__":
    main(*sys.argv[1:3])
