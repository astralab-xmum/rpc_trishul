"""2D (x-y) finite-element model of the RPC strip weighting field (strips along z).

Same layer stack and material constants as the 3D Elmer model (elmer/rpc.geo).
Variants:
  elmer      dielectric inter-strip gaps, honeycomb, air box with grounded outer boundary
  shield     as elmer, plus a grounded plane on the outer face of the honeycomb
  gapground  as elmer, but the strip plane is a full conductor (gaps grounded); air above
  paraplate  infinite layers between two grounded planes at the outer Mylar faces
             (ComponentParallelPlate boundary conditions)
The bottom read-out plane is a grounded conductor in all variants.
P2 Lagrange elements (scikit-fem), direct solve.
"""
import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
import numpy as np, gmsh, skfem
from skfem import MeshTri, Basis, ElementTriP2, ElementTriP1, BilinearForm, asm, condense, solve
from skfem.helpers import dot, grad

EPS = dict(gas=1.0, glass=7.0, spacer=3.0, mylar=3.1, graphite=1.0, honey=1.05, air=1.0)
dCu, dMy, dGr, dGl, dGas, dHc = 0.005, 0.010, 0.002, 0.300, 0.200, 0.500
yG = dGas / 2
yGl, yGr, yMy, yCu, yHc = yG + dGl, yG + dGl + dGr, yG + dGl + dGr + dMy, yG + dGl + dGr + dMy + dCu, yG + dGl + dGr + dMy + dCu + dHc
HX, GX = 5.0, 4.5


def strips(n, w, g):
    p = w + g
    return [(i - (n - 1) / 2) * p for i in range(n)]


def build(n, w, g, variant="elmer", pad=8.0, h=0.05, hthin=None, hedge=None, L_pp=30.0):
    """Return (mesh, eps_per_element, dirichlet dict {value: facet indices})."""
    hthin = hthin or min(h, 0.01)
    hedge = hedge or h / 2
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("rpc2d"); occ = gmsh.model.occ
    regs = []  # (tag, material)

    def rect(x0, y0, x1, y1, mat):
        t = occ.addRectangle(x0, y0, 0, x1 - x0, y1 - y0); regs.append((t, mat)); return t

    xc = strips(n, w, g)
    if variant == "paraplate":
        X = L_pp
        rect(-X, -yG, X, yG, "gas")
        for s in (1, -1):
            lo, hi = sorted([s * yG, s * yGl]); rect(-X, lo, X, hi, "glass")
            lo, hi = sorted([s * yGl, s * yGr]); rect(-X, lo, X, hi, "graphite")
            lo, hi = sorted([s * yGr, s * yMy]); rect(-X, lo, X, hi, "mylar")
        ytop, ybot = yMy, -yMy
    else:
        XA = HX + pad; YA = yHc + pad
        box = occ.addRectangle(-XA, -YA, 0, 2 * XA, 2 * YA)
        rect(-GX, -yG, GX, yG, "gas")
        rect(-HX, -yG, -GX, yG, "spacer"); rect(GX, -yG, HX, yG, "spacer")
        for s in (1, -1):
            lo, hi = sorted([s * yG, s * yGl]); rect(-HX, lo, HX, hi, "glass")
            lo, hi = sorted([s * yGl, s * yGr]); rect(-GX, lo, GX, hi, "graphite")
            lo, hi = sorted([s * yGr, s * yMy]); rect(-GX, lo, GX, hi, "mylar")
            lo, hi = sorted([s * yCu, s * yHc]); rect(-HX, lo, HX, hi, "honey")
        if variant == "elmer" or variant == "shield":
            top_cond = [(c - w / 2, c + w / 2) for c in xc]
        else:  # gapground: the whole strip plane is a conductor, split at the strip edges
            edges = sorted([-GX, GX] + [c + s_ * w / 2 for c in xc for s_ in (-1, 1)])
            top_cond = [(a, b) for a, b in zip(edges[:-1], edges[1:]) if b - a > 1e-9]
        conds = [occ.addRectangle(a, yMy, 0, b - a, dCu) for a, b in top_cond]
        conds.append(occ.addRectangle(-GX, -yCu, 0, 2 * GX, dCu))  # bottom plane, grounded
        if variant == "shield":
            conds.append(occ.addRectangle(-XA, yHc, 0, 2 * XA, YA - yHc))  # grounded half-space above honeycomb
        occ.synchronize()
        out, _ = occ.cut([(2, box)], [(2, c) for c in conds], removeObject=True, removeTool=True)
        air = [t for d, t in out]
    occ.synchronize()
    allsurf = [(2, t) for t, _ in regs] + ([] if variant == "paraplate" else [(2, a) for a in air])
    occ.fragment(allsurf, [])
    occ.synchronize()

    # material by centre-of-mass point location
    def material(cx, cy):
        ay = abs(cy)
        if variant != "paraplate" and abs(cx) > HX and ay < yHc: return "air"
        if ay < yG: return "spacer" if (variant != "paraplate" and abs(cx) > GX) else "gas"
        if ay < yGl: return "glass" if abs(cx) < HX else "air"
        if ay < yGr: return "graphite" if (variant == "paraplate" or abs(cx) < GX) else "air"
        if ay < yMy: return "mylar" if (variant == "paraplate" or abs(cx) < GX) else "air"
        if ay < yCu: return "air"   # strip-plane gaps (dielectric) -> air
        if ay < yHc: return "honey" if abs(cx) < HX else "air"
        return "air"
    phys = {}
    for d, t in gmsh.model.getEntities(2):
        cx, cy, _ = occ.getCenterOfMass(2, t)
        phys.setdefault(material(cx, cy), []).append(t)
    mats = sorted(phys)
    for i, m in enumerate(mats):
        gmsh.model.addPhysicalGroup(2, phys[m], i + 1)

    # mesh size: fine in thin layers and at strip edges
    f = gmsh.model.mesh.field
    b1 = f.add("Box"); f.setNumber(b1, "VIn", hthin); f.setNumber(b1, "VOut", 10 * h)
    for k, v in dict(XMin=-HX - 0.2, XMax=HX + 0.2, YMin=-yCu - 0.01, YMax=yCu + 0.01).items(): f.setNumber(b1, k, v)
    if variant == "paraplate":
        for k, v in dict(XMin=-12, XMax=12).items(): f.setNumber(b1, k, v)
    b2 = f.add("Box"); f.setNumber(b2, "VIn", h); f.setNumber(b2, "VOut", 10 * h)
    for k, v in dict(XMin=-HX - 0.5, XMax=HX + 0.5, YMin=-yHc - 0.3, YMax=yHc + 0.3).items(): f.setNumber(b2, k, v)
    pts = []
    for c in xc:
        for e in (c - w / 2, c + w / 2):
            pts.append(occ.addPoint(e, yMy, 0))
    occ.synchronize()
    dist = f.add("Distance"); f.setNumbers(dist, "PointsList", pts)
    th = f.add("Threshold"); f.setNumber(th, "InField", dist)
    f.setNumber(th, "SizeMin", hedge); f.setNumber(th, "SizeMax", 10 * h); f.setNumber(th, "DistMin", 0.01); f.setNumber(th, "DistMax", 0.5)
    th2 = f.add("Threshold"); f.setNumber(th2, "InField", dist)  # thin-layer size near edges too
    mn = f.add("Min"); f.setNumbers(mn, "FieldsList", [b1, b2, th])
    f.setAsBackgroundMesh(mn)
    for o in ("Mesh.MeshSizeExtendFromBoundary", "Mesh.MeshSizeFromPoints", "Mesh.MeshSizeFromCurvature"):
        gmsh.option.setNumber(o, 0)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.model.mesh.generate(2)
    nodeTags, coords, _ = gmsh.model.mesh.getNodes()
    xy = coords.reshape(-1, 3)[:, :2]
    idx = {t: i for i, t in enumerate(nodeTags)}
    tris, eps = [], []
    for i, m in enumerate(mats):
        for t in phys[m]:
            et, _, en = gmsh.model.mesh.getElements(2, t)
            for typ, conn in zip(et, en):
                if typ != 2: continue
                c = np.array([idx[v] for v in conn]).reshape(-1, 3)
                tris.append(c); eps += [EPS[m]] * len(c)
    gmsh.finalize()
    T = np.vstack(tris)
    used = np.unique(T); remap = -np.ones(len(xy), int); remap[used] = np.arange(len(used))
    mesh = MeshTri(xy[used].T, remap[T].T)
    return mesh, np.array(eps), xc, (ytop if variant == "paraplate" else None), (ybot if variant == "paraplate" else None)


def solve_weighting(n, w, g, k=None, variant="elmer", order=2, **kw):
    """Weighting potential of top strip k (default: centre strip). Returns a callable V(x,y)."""
    mesh, eps, xc, ytop, ybot = build(n, w, g, variant=variant, **kw)
    k = n // 2 if k is None else k
    el = ElementTriP2() if order == 2 else ElementTriP1()
    basis = Basis(mesh, el)
    epsq = np.repeat(eps[:, None], basis.X.shape[1], axis=1)

    @BilinearForm
    def a(u, v, w_):
        return w_["e"] * dot(grad(u), grad(v))
    A = asm(a, basis, e=epsq)
    x = basis.zeros()
    f = mesh.facets; fm = mesh.p[:, f].mean(axis=1)   # facet midpoints
    bfac = mesh.boundary_facets()
    mx, my = fm[0, bfac], fm[1, bfac]
    tol = 1e-6
    if variant == "paraplate":
        on_top = np.abs(my - ytop) < tol
        on_bot = np.abs(my - ybot) < tol
        live = on_top & (np.abs(mx - xc[k]) < w / 2)
        fixed0 = bfac[(on_top | on_bot) & ~live]; fixed1 = bfac[live]
    else:
        # conductor facets: boundary facets inside the stack footprint; outer box: |x| or |y| at box edge
        inner = (np.abs(mx) < HX + 1e-3) & (np.abs(my) < yHc + 1e-3)
        live = inner & (my > yMy - tol) & (my < yCu + tol) & (np.abs(mx - xc[k]) <= w / 2 + 1e-9)
        fixed1 = bfac[live]
        fixed0 = bfac[~live]
    D0 = basis.get_dofs(fixed0).all(); D1 = basis.get_dofs(fixed1).all()
    x[D1] = 1.0
    D = np.unique(np.concatenate([D0, D1]))
    sol = solve(*condense(A, np.zeros(A.shape[0]), x=x, D=D))
    return basis, sol, mesh


def profile(basis, sol, xs, y):
    P = basis.probes(np.vstack([xs, np.full_like(xs, y)]))
    return P @ sol


def dVw(basis, sol, xs):
    """Weighting-potential difference across the gas gap, top minus bottom gas boundary."""
    return profile(basis, sol, xs, yG - 1e-6) - profile(basis, sol, xs, -yG + 1e-6)
