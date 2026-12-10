#!/usr/bin/env python3
"""Build the full set of strip weighting maps from the independent ones, using the detector symmetry.

The detector (square footprint, symmetric stack, strips centred on the middle) has two symmetries:
  * mirror:    strip k and strip n+1-k of one plane are mirror images: T_(n+1-k)(x,y,z) = T_k(-x,y,z)
  * rotation:  bottom strip k is top strip k turned by 90 deg about y and mirrored in y:  B_k(x,y,z) = T_k(z,-y,x)
              (fields: Bx = Tz, By = -Ty, Bz = Tx, V = V, all evaluated at (z,-y,x))
so only the top strips 1..ceil(n/2) have to be solved: ceil(n/2) Elmer solves instead of 2n.

  python3 symmetrize_maps.py --dir . --prefix Elmer --n 5            # writes the missing maps
  python3 symmetrize_maps.py --dir . --prefix Elmer --n 3 --check    # compares reconstructed with EXISTING maps (does not overwrite)

--check on a complete set (e.g. a case with every strip solved) measures the symmetry error of the method; for Elmer it should be at the mesh-noise level
(~1e-4 in Vw). Files: <prefix>_weighting_<top|bottom>_strip<k>_XYZ.dat, columns x y z Fx Fy Fz V active; grid x/z symmetric about 0, nx = nz, y symmetric."""
import argparse, os
import numpy as np


def load(fn):
    d = np.loadtxt(fn, comments="#")
    x, y, z = (np.unique(d[:, i]) for i in range(3))
    n = (len(x), len(y), len(z))
    A = {k: d[:, c].reshape(n) for k, c in (("Fx", 3), ("Fy", 4), ("Fz", 5), ("V", 6), ("act", 7))}
    return x, y, z, A


def check_grid(x, y, z):
    assert len(x) == len(z) and np.allclose(x, z), "rotation needs nx = nz with identical node positions"
    assert np.allclose(y, -y[::-1]) and np.allclose(x, -x[::-1]), "grid must be symmetric about 0"


def mirror(A):       # (x,y,z) -> (-x,y,z)
    return {"Fx": -A["Fx"][::-1], "Fy": A["Fy"][::-1], "Fz": A["Fz"][::-1], "V": A["V"][::-1], "act": A["act"][::-1]}


def rotate(A):       # bottom(x,y,z) = top(z,-y,x)
    tr = lambda a: np.transpose(a, (2, 1, 0))[:, ::-1, :]
    return {"Fx": tr(A["Fz"]), "Fy": -tr(A["Fy"]), "Fz": tr(A["Fx"]), "V": tr(A["V"]), "act": tr(A["act"])}


def write(fn, x, y, z, A, note):
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    d = np.c_[X.ravel(), Y.ravel(), Z.ravel(), A["Fx"].ravel(), A["Fy"].ravel(), A["Fz"].ravel(), A["V"].ravel(), (A["act"].ravel() > 0.5).astype(int)]
    hdr = (f"{note}\nFormat: XYZ\nColumns: x[cm] y[cm] z[cm] Ewx[1/cm] Ewy[1/cm] Ewz[1/cm] Vw[-] active[0/1]\n"
           f"XMIN = {x[0]}, XMAX = {x[-1]}, NX = {len(x)}\nYMIN = {y[0]}, YMAX = {y[-1]}, NY = {len(y)}\nZMIN = {z[0]}, ZMAX = {z[-1]}, NZ = {len(z)}")
    np.savetxt(fn, d, fmt="%.12e", header=hdr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="."); ap.add_argument("--prefix", required=True); ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--force", action="store_true", help="rewrite reconstructed maps that already exist")
    a = ap.parse_args()
    n, half = a.n, (a.n + 1) // 2
    path = lambda plane, k: os.path.join(a.dir, f"{a.prefix}_weighting_{plane}_strip{k}_XYZ.dat")
    top = {}
    for k in range(1, half + 1):
        if not os.path.exists(path("top", k)): raise SystemExit(f"missing independent map {path('top', k)}")
        x, y, z, top[k] = load(path("top", k)); check_grid(x, y, z)
    new = {}
    for k in range(1, n + 1):
        src = k if k <= half else n + 1 - k
        T = top[src] if k <= half else mirror(top[src])
        new[("top", k)] = (T, f"reconstructed from top strip {src} by mirror x -> -x" if k > half else f"solved (top strip {k})")
        new[("bottom", k)] = (rotate(T), f"reconstructed from top strip {k if k <= half else src}"
                              + (" by mirror and " if k > half else " by ") + "90 deg rotation + y mirror")
    worst = {}
    for (plane, k), (A, note) in new.items():
        fn = path(plane, k)
        if a.check:
            if not os.path.exists(fn): continue
            _, _, _, B = load(fn)
            if (plane, k) == ("top", k) and k <= half: continue
            act = (A["act"] > 0.5) & (B["act"] > 0.5)
            rv = np.sqrt(np.mean((A["V"] - B["V"])[act] ** 2)); mv = np.abs((A["V"] - B["V"])[act]).max()
            ry = np.sqrt(np.mean((A["Fy"] - B["Fy"])[act] ** 2)); my = np.abs((A["Fy"] - B["Fy"])[act]).max()
            print(f"{plane:6} strip {k}: reconstructed vs existing   Vw rms {rv:.2e} max {mv:.2e}   Ew,y rms {ry:.2e} max {my:.2e}  [1/cm]")
            worst[(plane, k)] = (rv, mv)
        elif not (plane == "top" and k <= half):
            if os.path.exists(fn) and not a.force:
                print("kept", fn); continue          # e.g. a strip that was solved, not mirrored
            if os.path.islink(fn):
                os.remove(fn)                         # never write through a link into the source folder
            write(fn, x, y, z, A, f"symmetrized map: {note}"); print("wrote", fn)
    if a.check and worst:
        print(f"\nlargest Vw rms difference: {max(v[0] for v in worst.values()):.2e}  (the method's symmetry error; Elmer: mesh-noise level ~1e-4)")


if __name__ == "__main__":
    main()
