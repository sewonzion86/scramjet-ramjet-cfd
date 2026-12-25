import sys, os, json, math, shutil
import numpy as np
import cantera as ct
from design import beta, oblique

ATM = {15: (216.65, 12111.0), 25: (221.55, 2549.2)}
R_AIR = 287.05; GAM = 1.4

def engine_geometry(kind, M0, s):
    d = {}
    if kind == "scram":
        ramps = [6.0, 6.0, 6.0]; yL = 0.30; L_iso = 0.20; comb_div = 2.0; L_comb = 0.45
        noz_low = 14.0; noz_up = 3.0; L_noz = 0.45; L_conv = 0.0; conv = 0.0
    else:
        ramps = [7.0, 7.0]; yL = 0.22; L_iso = 0.12; comb_div = 0.0; L_comb = 0.45
        noz_low = 8.0; noz_up = 4.0; L_noz = 0.30; L_conv = 0.20; conv = 8.0
    M = M0; cum = 0.0; alphas = []
    for dd in ramps:
        b = beta(M, dd); alphas.append(math.degrees(b) + cum); cum += dd
        M = oblique(M, dd)[1]
    xL = yL / math.tan(math.radians(alphas[0]))
    corners = [(0.0, 0.0)]
    cum = ramps[0]
    for i in range(1, len(ramps)):
        xp, yp = corners[-1]
        ta = math.tan(math.radians(alphas[i])); tw = math.tan(math.radians(cum))
        x = (yL - yp + xp * tw - xL * ta) / (tw - ta)
        corners.append((x, yp + (x - xp) * tw)); cum += ramps[i]
    yw_lip = corners[-1][1] + (xL - corners[-1][0]) * math.tan(math.radians(cum))
    d.update(ramps=ramps, yL=yL, xL=xL, corners=corners, yw_lip=yw_lip, alphas=alphas, Mend=M,
             L_iso=L_iso, comb_div=comb_div, L_comb=L_comb, noz_low=noz_low, noz_up=noz_up, L_noz=L_noz, L_conv=L_conv, conv=conv,
             h_lip=yL - yw_lip)
    return d

def build_blockmesh(kind, M0, s, g, res=1.0):
    xL = g["xL"]; yL = g["yL"]; ywl = g["yw_lip"]; h = yL - ywl
    xs0 = xL + g["L_iso"]
    st_len = 0.032; st_half = 6.0
    hb = 2 * st_len * math.tan(math.radians(st_half))
    xs1 = xs0 + st_len
    ym = ywl + h / 2
    slot = 0.0025
    xc1 = xs0 + g["L_comb"]; Lc = g.get("L_conv", 0.0); xt = xc1 + Lc; xe = xt + g["L_noz"]; tc = math.tan(math.radians(g.get("conv", 0.0)))
    td = math.tan(math.radians(g["comb_div"])); tl = math.tan(math.radians(g["noz_low"])); tu = math.tan(math.radians(g["noz_up"]))
    def yb(x):
        if x <= xL:
            pts = g["corners"]; ang = np.cumsum([0] + g["ramps"])
            y = 0.0
            for i, (cx, cy) in enumerate(pts):
                nx_ = pts[i + 1][0] if i + 1 < len(pts) else xL
                if x <= nx_ or i == len(pts) - 1:
                    return cy + (x - cx) * math.tan(math.radians(sum(g["ramps"][:i + 1])))
        if x <= xs0: return ywl
        if x <= xc1: return ywl - (x - xs0) * td
        yb1 = ywl - (xc1 - xs0) * td
        if x <= xt: return yb1 + (x - xc1) * tc
        return yb1 + Lc * tc - (x - xt) * tl
    def yt(x):
        if x <= xL: return yL
        if x <= xs0: return yL
        if x <= xc1: return yL + (x - xs0) * td
        yt1 = yL + (xc1 - xs0) * td
        if x <= xt: return yt1 - (x - xc1) * tc
        return yt1 - Lc * tc + (x - xt) * tu
    def ymid(x):
        if x <= xs0: return 0.5 * (yb(x) + yt(x))
        return ym
    xs = [0.0] + [c[0] for c in g["corners"][1:]] + [xL, xs0, xs1, xc1] + ([xt] if Lc > 0 else []) + [xe]
    segs = []
    for a, b in zip(xs[:-1], xs[1:]):
        segs.append((a, b))
    def dxt(a, b):
        if b <= xL: return 0.009 / res
        if b <= xs0: return 0.0025 / res
        if b <= xs1: return 0.0020 / res
        if b <= xc1: return 0.0022 / res
        return 0.0035 / res
    verts = {}; vl = []
    def V(x, y):
        k = (round(x, 9), round(y, 9))
        if k not in verts:
            verts[k] = len(vl); vl.append((x, y))
        return verts[k]
    blocks = []; patches = {"inlet": [], "top": [], "wall": [], "fuel": [], "outlet": [], "strut": [], "base": []}
    zt = 0.01 * s
    row_ny_wall = lambda hgt, dy: max(3, int(math.ceil(hgt / dy)))
    dyf = 0.007 / res; dyc = 0.0016 / res
    NYROW = max(6, int(math.ceil((h / 2) / dyc)))
    for si, (a, b) in enumerate(segs):
        nx = max(2, int(math.ceil((b - a) / dxt(a, b))))
        instrut = abs(a - xs0) < 1e-12 and abs(b - xs1) < 1e-12
        after = a >= xs1 - 1e-12
        rows = []
        if a >= xs1 - 1e-12:
            rows = [("L", yb(a), ym - hb / 2, "grade_low"), ("M1", None, None, None), ("M2", None, None, None), ("M3", None, None, None), ("U", None, None, None)]
        if not after and not instrut:
            ya_low, yb_low = yb(a), yb(b); ya_up, yb_up = yt(a), yt(b); ma, mb = ymid(a), ymid(b)
            hh = 0.5 * (ya_up - ya_low + yb_up - yb_low) / 2
            ny = NYROW
            rows = [("L", (ya_low, yb_low), (ma, mb), ny, +1), ("U", (ma, mb), (ya_up, yb_up), ny, -1)]
        elif instrut:
            f = lambda x: (x - xs0) / st_len * hb / 2
            ya_low, yb_low = yb(a), yb(b); ya_up, yb_up = yt(a), yt(b)
            lo_top = (ym, ym - hb / 2); up_bot = (ym, ym + hb / 2)
            hh = (ya_up - ya_low) / 2
            ny = NYROW
            rows = [("L", (ya_low, yb_low), lo_top, ny, +1), ("U", up_bot, (ya_up, yb_up), ny, -1)]
        else:
            ya_low, yb_low = yb(a), yb(b); ya_up, yb_up = yt(a), yt(b)
            hh = ((ya_up - ya_low) - hb) / 2
            hh = 0.5 * ((ya_up - ya_low) + (yb_up - yb_low)) / 2 - hb / 2
            ny = NYROW
            m1 = (ym - hb / 2, ym - hb / 2); m1t = (ym - slot / 2, ym - slot / 2); m2t = (ym + slot / 2, ym + slot / 2); m3t = (ym + hb / 2, ym + hb / 2)
            rows = [("L", (ya_low, yb_low), m1, ny, +1), ("M1", m1, m1t, 3, 0), ("M2", m1t, m2t, 3, 0), ("M3", m2t, m3t, 3, 0), ("U", m3t, (ya_up, yb_up), ny, -1)]
        for (rn, lo, hi, ny, gd) in rows:
            v0 = V(a, lo[0]); v1 = V(b, lo[1]); v2 = V(b, hi[1]); v3 = V(a, hi[0])
            gr = 1.0
            if gd == +1: gr = 1 / 6.0
            if gd == -1: gr = 6.0
            if gd == +1: gr = 5.0
            if gd == -1: gr = 1 / 5.0
            blocks.append((v0, v1, v2, v3, nx, ny, gr))
            bi = len(blocks) - 1
            first = (si == 0)
            if first and rn in ("L", "U"): patches["inlet"].append((v3, v0))
            if rn == "L" and True: patches["wall"].append((v0, v1))
            if rn == "U":
                if b <= xL + 1e-12: patches["top"].append((v2, v3))
                else: patches["wall"].append((v2, v3))
            if instrut and rn == "L": patches["strut"].append((v3, v2))
            if instrut and rn == "U": patches["strut"].append((v0, v1))
            if after and a < xs1 + 1e-12:
                if rn in ("M1", "M3"): patches["base"].append((v3, v0))
                if rn == "M2": patches["fuel"].append((v3, v0))
            if b >= xe - 1e-12: patches["outlet"].append((v1, v2))
    return vl, blocks, patches, dict(xL=xL, xs0=xs0, xs1=xs1, xc1=xc1, xe=xe, hb=hb, slot=slot, ym=ym, h=h, zt=zt)

def write_blockmesh(path, vl, blocks, patches, s):
    zt = 0.01 * s
    out = ["FoamFile{version 2.0;format ascii;class dictionary;object blockMeshDict;}", "convertToMeters 1;", "vertices", "("]
    for (x, y) in vl: out.append(f"  ({x*s:.9f} {y*s:.9f} 0)")
    for (x, y) in vl: out.append(f"  ({x*s:.9f} {y*s:.9f} {zt:.9f})")
    nv = len(vl)
    out.append(");"); out.append("blocks"); out.append("(")
    for (v0, v1, v2, v3, nx, ny, gr) in blocks:
        out.append(f"  hex ( {v0} {v1} {v2} {v3} {v0+nv} {v1+nv} {v2+nv} {v3+nv} ) ({nx} {ny} 1) simpleGrading (1 {gr} 1)")
    out.append(");"); out.append("edges ( );"); out.append("boundary"); out.append("(")
    types = {"inlet": "patch", "top": "patch", "wall": "wall", "fuel": "patch", "outlet": "patch", "strut": "wall", "base": "wall"}
    for nme, edges in patches.items():
        if not edges: continue
        out.append(f"  {nme}"); out.append("  {"); out.append(f"    type {types[nme]};"); out.append("    faces (")
        for (p, q) in edges: out.append(f"      ( {p} {q} {q+nv} {p+nv} )")
        out.append("    );"); out.append("  }")
    out.append("  frontAndBack"); out.append("  {"); out.append("    type empty;"); out.append("    faces (")
    for (v0, v1, v2, v3, *_ ) in blocks:
        out.append(f"      ( {v0} {v3} {v2} {v1} )"); out.append(f"      ( {v0+nv} {v1+nv} {v2+nv} {v3+nv} )")
    out.append("    );"); out.append("  }"); out.append(");"); out.append("mergePatchPairs ( );")
    open(path, "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    kind = sys.argv[1]; M0 = float(sys.argv[2]); s = float(sys.argv[3])
    g = engine_geometry(kind, M0, s)
    print(json.dumps({k: (v if not isinstance(v, (list, tuple)) else [list(x) if isinstance(x, tuple) else x for x in v]) for k, v in g.items()}, indent=1))
    vl, blocks, patches, info = build_blockmesh(kind, M0, s, g)
    print(info, len(blocks), "blocks", sum(b[4] * b[5] for b in blocks), "cells")

HEAD = lambda cls, obj, loc="": f'FoamFile\n{{\n version 2.0;\n format ascii;\n class {cls};\n {("location "+chr(34)+loc+chr(34)+";") if loc else ""}\n object {obj};\n}}\n'
def vf(name, dims, internal, bcs, cls="volScalarField"):
    s = HEAD(cls, name) + f"dimensions {dims};\ninternalField uniform {internal};\nboundaryField\n{{\n"
    for p, b in bcs.items(): s += f" {p}\n {{\n" + "".join(f"  {l}\n" for l in b.strip().split("\n")) + " }\n"
    return s + "}\n"
def thermo_text():
    g = ct.Solution("h2o2.yaml"); out = ""
    tr = {"H2": (6.896e-7, 97.0), "O2": (1.458e-6, 110.4), "H2O": (1.458e-6, 110.4), "N2": (1.458e-6, 110.4)}
    el = {"H2": "H 2", "O2": "O 2", "H2O": "H 2; O 1", "N2": "N 2"}
    for n in ("H2", "O2", "H2O", "N2"):
        sp = g.species(n); c = sp.thermo.coeffs; hi = list(c[1:8]); lo = list(c[8:15])
        if n == 'H2O': hi[5] += 4366.0; lo[5] += 4366.0
        f = lambda a: " ".join(f"{x:.10e}" for x in a)
        out += f"{n}\n{{\n specie {{ molWeight {g.molecular_weights[g.species_index(n)]:.5f}; }}\n thermodynamics\n {{\n  Tlow 200; Thigh 3500; Tcommon {c[0]:.1f};\n  highCpCoeffs ( {f(hi)} );\n  lowCpCoeffs ( {f(lo)} );\n }}\n transport {{ As {tr[n][0]:.4e}; Ts {tr[n][1]}; }}\n elements {{ {el[n]}; }}\n}}\n\n"
    return HEAD("dictionary", "thermo") + out
def make_case(name, kind, M0, s, alt, react, A=4.53e9, Ta=10360.0, res=1.0, endtime_full=6e-3, maxCo=1.0, phi_fuelp=40000.0):
    T0, p0 = ATM[alt]; a0 = math.sqrt(GAM * R_AIR * T0); U0 = M0 * a0
    g = engine_geometry(kind, M0, s)
    vl, blocks, patches, info = build_blockmesh(kind, M0, s, g, res)
    case = f"runs/{name}"; shutil.rmtree(case, ignore_errors=True)
    for d in ("0", "constant", "system"): os.makedirs(f"{case}/{d}")
    write_blockmesh(f"{case}/system/blockMeshDict", vl, blocks, patches, s)
    open(f"{case}/constant/thermo", "w").write(thermo_text())
    rx = HEAD("dictionary", "reactions") + "elements 3 ( O H N );\nspecies 4 ( H2 O2 H2O N2 );\nreactions\n{\n"
    rx += f" r0\n {{\n  type irreversibleArrheniusReaction;\n  reaction \"2H2^1 + O2^1 = 2H2O\";\n  A {A:.6e};\n  beta 0;\n  Ta {Ta:.1f};\n }}\n}}\n"
    open(f"{case}/constant/reactions", "w").write(rx)
    open(f"{case}/constant/thermophysicalProperties", "w").write(HEAD("dictionary", "thermophysicalProperties") + """
thermoType { type heRhoThermo; mixture reactingMixture; transport sutherland; thermo janaf; energy sensibleEnthalpy; equationOfState perfectGas; specie specie; }
inertSpecie N2;
chemistryReader foamChemistryReader;
foamChemistryFile "$FOAM_CASE/constant/reactions";
foamChemistryThermoFile "$FOAM_CASE/constant/thermo";
""")
    open(f"{case}/constant/chemistryProperties", "w").write(HEAD("dictionary", "chemistryProperties") + f"""
chemistryType {{ solver ode; }}
chemistry {'on' if react else 'off'};
initialChemicalTimeStep 1e-8;
odeCoeffs {{ solver seulex; absTol 1e-12; relTol 1e-2; }}
""")
    open(f"{case}/constant/combustionProperties", "w").write(HEAD("dictionary", "combustionProperties") + (f"combustionModel PaSR;\nPaSRCoeffs {{ Cmix 1.0; turbulentReaction yes; }}\n" if react else "combustionModel none;\n"))
    open(f"{case}/constant/turbulenceProperties", "w").write(HEAD("dictionary", "turbulenceProperties") + "simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }\n")
    open(f"{case}/constant/g", "w").write(HEAD("uniformDimensionedVectorField", "g") + "dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n")
    open(f"{case}/constant/hRef", "w").write(HEAD("uniformDimensionedScalarField", "hRef") + "dimensions [0 2 -2 0 0 0 0];\nvalue 0;\n")
    k0 = 1.5 * (0.01 * U0) ** 2; w0 = math.sqrt(k0) / (0.5477 * 0.01 * s * 3)
    cc = {"inlet", "top"}
    def fx(val): return f"type fixedValue;\nvalue uniform {val};"
    zg = "type zeroGradient;"
    Uf = f"(({0} {0} {0}))"
    wallp = {"wall": zg, "strut": zg, "base": zg}
    def allb(inl, top, out, wall, fuel): 
        d = {"inlet": inl, "top": top, "outlet": out, "wall": wall, "strut": wall, "base": wall, "fuel": fuel, "frontAndBack": "type empty;"}
        return d
    Uin = f"({U0:.3f} 0 0)"; Ufuel = "(1203 0 0)"
    wf = "type noSlip;"
    files = {}
    files["p"] = vf("p", "[1 -1 -2 0 0 0 0]", p0, allb(fx(p0), f"type freestreamPressure;\nfreestreamValue uniform {p0};\nsupersonic true;\nvalue uniform {p0};", zg, zg, fx(phi_fuelp)))
    files["T"] = vf("T", "[0 0 0 1 0 0 0]", T0, allb(fx(T0), f"type inletOutlet;\ninletValue uniform {T0};\nvalue uniform {T0};", zg, zg, fx(250.0)))
    files["U"] = vf("U", "[0 1 -1 0 0 0 0]", Uin, allb(fx(Uin), f"type freestreamVelocity;\nfreestreamValue uniform {Uin};\nvalue uniform {Uin};", zg, wf, fx(Ufuel)), "volVectorField")
    files["k"] = vf("k", "[0 2 -2 0 0 0 0]", k0, allb(fx(k0), fx(k0), zg, "type kqRWallFunction;\nvalue uniform %g;" % k0, fx(k0 * 2)))
    files["omega"] = vf("omega", "[0 0 -1 0 0 0 0]", w0, allb(fx(w0), fx(w0), zg, "type omegaWallFunction;\nvalue uniform %g;" % w0, fx(w0 * 2)))
    files["nut"] = vf("nut", "[0 2 -1 0 0 0 0]", 0, allb("type calculated;\nvalue uniform 0;", "type calculated;\nvalue uniform 0;", "type calculated;\nvalue uniform 0;", "type nutkWallFunction;\nvalue uniform 0;", "type calculated;\nvalue uniform 0;"))
    files["alphat"] = vf("alphat", "[1 -1 -1 0 0 0 0]", 0, allb("type calculated;\nvalue uniform 0;", "type calculated;\nvalue uniform 0;", "type calculated;\nvalue uniform 0;", "type compressible::alphatWallFunction;\nPrt 0.85;\nvalue uniform 0;", "type calculated;\nvalue uniform 0;"))
    yin = {"H2": 0.0, "O2": 0.233, "H2O": 0.0, "N2": 0.767}
    for sp in ("H2", "O2", "H2O", "N2"):
        yf = 1.0 if sp == "H2" else 0.0
        files[sp] = vf(sp, "[0 0 0 0 0 0 0]", yin[sp], allb(fx(yin[sp]), fx(yin[sp]), zg, zg, fx(yf)))
    for n, t in files.items(): open(f"{case}/0/{n}", "w").write(t)
    tend = endtime_full * s
    open(f"{case}/system/controlDict", "w").write(HEAD("dictionary", "controlDict") + f"""
application rhoReactingFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {tend:.6e};
deltaT {1e-7*s:.3e}; writeControl adjustableRunTime; writeInterval {tend/8:.6e};
purgeWrite 0; writeFormat ascii; writePrecision 8; timeFormat general; timePrecision 8;
runTimeModifiable no; adjustTimeStep yes; maxCo {maxCo}; maxDeltaT {2e-6*s:.3e};
""")
    open(f"{case}/system/fvSchemes", "w").write(HEAD("dictionary", "fvSchemes") + """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; limited cellLimited Gauss linear 1; grad(U) cellLimited Gauss linear 1; }
divSchemes
{
 default none;
 div(phi,U) Gauss upwind;
 div(phi,Yi_h) Gauss upwind;
 div(phi,K) Gauss limitedLinear 1;
 div(phi,k) Gauss upwind;
 div(phi,omega) Gauss upwind;
 div(phiv,p) Gauss upwind;
 div(phid,p) Gauss upwind;
 div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
""")
    open(f"{case}/system/fvSolution", "w").write(HEAD("dictionary", "fvSolution") + """
solvers
{
 "rho.*" { solver diagonal; }
 p { solver GAMG; smoother GaussSeidel; tolerance 1e-9; relTol 0.01; }
 pFinal { $p; relTol 0; }
 "(U|h|k|omega|Yi|O2|N2|H2|H2O)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0.01; }
 "(U|h|k|omega|Yi|O2|N2|H2|H2O)Final" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0; transonic yes; pMin 1000; pMax 2e6; }
""")
    json.dump(dict(name=name, kind=kind, M0=M0, s=s, alt=alt, react=react, A=A, Ta=Ta, p0=p0, T0=T0, U0=U0, geom={k: v for k, v in g.items()}, info=info, cells=sum(b[4] * b[5] for b in blocks)), open(f"{case}/meta.json", "w"), default=str)
    return case, info
