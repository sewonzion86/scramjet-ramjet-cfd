import json
import sys

from gen import make_case

DICT = "FoamFile{version 2.0;format ascii;class dictionary;object %s;}\n"


def main(name, kind, mach, scale, altitude, factor="0.5", react="1"):
    s = float(scale)
    case, info = make_case(name, kind, float(mach), s, int(altitude), int(react), res=float(factor))
    x, y = info["xs1"], info["ym"]
    if int(react):
        with open(f"{case}/system/topoSetDict", "w") as f:
            f.write(DICT % "topoSetDict")
            f.write("actions ( { name pilot; type cellSet; action new; source boxToCell; "
                    f"sourceInfo {{ box ({x} {y - 0.010 * s} -1) ({x + 0.03 * s} {y + 0.010 * s} 1); }} }} );\n")
        with open(f"{case}/constant/fvOptions", "w") as f:
            f.write(DICT % "fvOptions")
            f.write("pilot { type fixedTemperatureConstraint; active yes; selectionMode cellSet; cellSet pilot; mode uniform; temperature 1600; }\n")
    print(f"{2.0e-3 * s:.4e} {4.5e-3 * s:.4e} {5e-4 * s:.4e}")


if __name__ == "__main__":
    main(*sys.argv[1:])
