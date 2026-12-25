import sys, re
import numpy as np
import gmsh

src, out = sys.argv[1], sys.argv[2]
txt = open(src).read()
scale = 1000.0 * float(re.search(r"convertToMeters\s+([0-9.eE+-]+)", txt).group(1))


def section(name):
    m = re.search(r"^%s\s*\(" % name, txt, re.M)
    i = m.end() - 1
    d = 0
    for j in range(i, len(txt)):
        if txt[j] == "(":
            d += 1
        elif txt[j] == ")":
            d -= 1
            if d == 0:
                return txt[i + 1:j]


num = r"[-+0-9.eE]+"
verts = np.array([[float(a) for a in m] for m in re.findall(r"\(\s*(%s)\s+(%s)\s+(%s)\s*\)" % (num, num, num), section("vertices"))]) * scale
blocks = [[int(v) for v in m.split()] for m in re.findall(r"hex\s*\(([0-9\s]+)\)", section("blocks"))]
ed = {}
esec = section("edges") or ""
for m in re.finditer(r"(spline|polyLine|BSpline)\s+(\d+)\s+(\d+)\s*\(((?:\s*\(\s*%s\s+%s\s+%s\s*\))+)\s*\)" % (num, num, num), esec):
    pts = [[float(a) for a in p] for p in re.findall(r"\(\s*(%s)\s+(%s)\s+(%s)\s*\)" % (num, num, num), m.group(4))]
    ed[(int(m.group(2)), int(m.group(3)))] = ("spline" if m.group(1) != "polyLine" else "poly", np.array(pts) * scale)
for m in re.finditer(r"arc\s+(\d+)\s+(\d+)\s*\(\s*(%s)\s+(%s)\s+(%s)\s*\)" % (num, num, num), esec):
    ed[(int(m.group(1)), int(m.group(2)))] = ("arc", np.array([[float(m.group(3)), float(m.group(4)), float(m.group(5))]]) * scale)

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
pc = {}
cc = {}


def P(i):
    if i not in pc:
        pc[i] = occ.addPoint(*verts[i])
    return pc[i]


def curve(a, b):
    key = (min(a, b), max(a, b))
    if key not in cc:
        if (a, b) in ed:
            k, pts = ed[(a, b)]
            fw = True
        elif (b, a) in ed:
            k, pts = ed[(b, a)]
            fw = False
        else:
            cc[key] = occ.addLine(P(key[0]), P(key[1]))
            return cc[key] if (a, b) == key else -cc[key]
        lo, hi = (a, b) if fw else (b, a)
        if k == "arc":
            mid = occ.addPoint(*pts[0])
            c = occ.addCircleArc(P(lo), mid, P(hi))
        else:
            mids = [occ.addPoint(*p) for p in pts]
            c = occ.addSpline([P(lo)] + mids + [P(hi)]) if k == "spline" else occ.addWire([occ.addLine(x, y) for x, y in zip([P(lo)] + mids, mids + [P(hi)])])
        cc[key] = (c, lo, hi)
    v = cc[key]
    if isinstance(v, tuple):
        c, lo, hi = v
        return c if (a, b) == (lo, hi) else -c
    return v if (a, b) == key else -v


solids = []
area = 0.0
thk = None
for b in blocks:
    q = b[:4]
    top = b[4:]
    t = verts[top[0], 2] - verts[q[0], 2]
    thk = t if thk is None else thk
    loop = [curve(q[i], q[(i + 1) % 4]) for i in range(4)]
    w = occ.addCurveLoop(loop)
    s = occ.addPlaneSurface([w])
    ex = occ.extrude([(2, s)], 0, 0, t)
    solids += [e for e in ex if e[0] == 3]
    poly = []
    for i in range(4):
        a, c = q[i], q[(i + 1) % 4]
        if (a, c) in ed and ed[(a, c)][0] != "arc":
            poly += [verts[a, :2]] + [p[:2] for p in ed[(a, c)][1]]
        elif (c, a) in ed and ed[(c, a)][0] != "arc":
            poly += [verts[a, :2]] + [p[:2] for p in ed[(c, a)][1][::-1]]
        else:
            poly += [verts[a, :2]]
    poly = np.array(poly)
    x, y = poly[:, 0], poly[:, 1]
    area += abs(0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)) * t
occ.synchronize()
if len(solids) > 1:
    res, _ = occ.fuse(solids[:1], solids[1:], removeObject=True, removeTool=True)
    occ.removeAllDuplicates()
    occ.synchronize()
gmsh.write(out)
vols = [e for e in gmsh.model.getEntities(3)]
bb = gmsh.model.getBoundingBox(-1, -1)
tot = sum(occ.getMass(3, e[1]) for e in vols)
print("%s: %d blocks, %d solid, volume %.6e mm3 (from the vertices %.6e), x %.1f to %.1f, y %.1f to %.1f, z %.1f to %.1f mm" % (out, len(blocks), len(vols), tot, area, bb[0], bb[3], bb[1], bb[4], bb[2], bb[5]))
gmsh.finalize()
