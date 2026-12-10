#!/usr/bin/env python3
"""Quality report for a gmsh mesh.   python3 mesh_report.py drift.msh [weight.msh ...]
Per physical volume: #tets, equivalent edge length h=(6*sqrt(2)*V)^(1/3), and quality
(SICN = signed inverse condition number, 1 = perfect, <=0 = invalid).  Also lists boundary
triangle counts and flags problems that would hurt an electrostatic FEM solve."""
import sys, math
import numpy as np, gmsh

VN = {1: "gas", 2: "glass", 3: "spacers (side+central)", 4: "mylar", 5: "honeycomb",
      6: "graphite dielectric", 7: "air box"}
def sname(t):
    return {10: "graphite bottom (0 V)", 11: "graphite top (+HV)", 99: "air-box outer"}.get(
        t, f"TopStrip{t-20}" if 21 <= t <= 23 else f"BottomStrip{t-30}" if 31 <= t <= 33 else "?")

def report(fn):
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(fn)
    m = gmsh.model
    nn = len(m.mesh.getNodes()[0])
    print(f"\n######## {fn}")
    print(f"nodes = {nn}")
    print(f"\n{'tag':>3} {'region':24} {'tets':>9} {'h mean':>7} {'h max':>7} {'SICN min':>9} {'1%':>8} {'median':>7} {'<1e-3':>7} {'<=0':>5}")
    tot = 0; bad_inv = 0; worst_gas = 1
    for dim, tag in m.getPhysicalGroups(3):
        tags = []
        for e in m.getEntitiesForPhysicalGroup(3, tag):
            et, el, _ = m.mesh.getElements(3, e)
            for t, ids in zip(et, el):
                if t == 4 or t == 11: tags += list(ids)       # linear / quadratic tets
        tags = np.array(tags, dtype=np.uint64)
        q = np.array(m.mesh.getElementQualities(tags, "minSICN"))
        v = np.array(m.mesh.getElementQualities(tags, "volume"))
        h = (6*math.sqrt(2)*v)**(1/3)
        n = len(tags); tot += n
        inv = int((q <= 0).sum()); bad_inv += inv
        if tag in (1, 2, 3): worst_gas = min(worst_gas, q.min())
        print(f"{tag:>3} {VN.get(tag,'?'):24} {n:>9} {h.mean():>7.3f} {h.max():>7.3f} {q.min():>9.2e} "
              f"{np.percentile(q,1):>8.2e} {np.median(q):>7.3f} {(q<1e-3).mean()*100:>6.2f}% {inv:>5}")
    print(f"total tets in physical volumes = {tot}")
    print(f"\n{'tag':>3} {'boundary':24} {'triangles':>9}")
    for dim, tag in m.getPhysicalGroups(2):
        n = 0
        for e in m.getEntitiesForPhysicalGroup(2, tag):
            et, el, _ = m.mesh.getElements(2, e)
            n += sum(len(x) for t, x in zip(et, el) if t in (2, 9))
        print(f"{tag:>3} {sname(tag):24} {n:>9}")
    print("\nVERDICT:")
    ok = True
    if bad_inv: print(f"  FAIL: {bad_inv} inverted/degenerate tets (SICN<=0)"); ok = False
    if worst_gas < 1e-2: print(f"  WARN: worst tet in gas/glass/spacer has SICN {worst_gas:.1e} (< 1e-2)"); ok = False
    if ok: print("  OK: no inverted tets; gas/glass/spacer quality acceptable")
    gmsh.finalize()
    return ok

if __name__ == "__main__":
    res = [report(f) for f in sys.argv[1:]]
    sys.exit(0 if all(res) else 1)
