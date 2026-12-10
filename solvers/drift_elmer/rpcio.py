"""Shared I/O + geometry helpers for the neBEM / Elmer / ComponentParallelPlate comparison study.

Map files (written by step1/step2 of every method) are plain text, one node per line:
    x y z Fx Fy Fz V active          (cm; V/cm or 1/cm; V or -)
ordered ix (outer), iy, iz (inner) on the RPCGrid mesh (101 x 21 x 101 by default).
Coordinates: gas gap centred at y = 0 (|y| <= 0.1 cm), x/z in-plane (+-5 cm).
Top strips run along z and are spaced along x; bottom strips run along x and are spaced along z.
"""
import os
import numpy as np

STRIP_CENTRES = {1: -3.0, 2: 0.0, 3: 3.0}      # cm  (RPCGeom::stripCenter)
STRIP_WIDTH = 2.8                                # cm
STRIP_HALF = 1.4
GAS_HALF = 0.1                                   # cm
SPACER_HALF = 0.55                               # cm, central spacer (11 mm square)


class Map:
    """A field map on a regular grid. Arrays are indexed [ix, iy, iz]."""

    def __init__(self, fn):
        d = np.loadtxt(fn, comments="#")
        self.fn = fn
        self.x, self.y, self.z = (np.unique(d[:, i]) for i in range(3))
        n = (len(self.x), len(self.y), len(self.z))
        if np.prod(n) != len(d):
            raise ValueError(f"{fn}: {len(d)} rows do not fill a {n} grid")
        sh = lambda c: d[:, c].reshape(n)
        # verify the assumed ordering (ix outer, iz inner)
        if not (np.allclose(sh(0)[:, 0, 0], self.x) and np.allclose(sh(2)[0, 0, :], self.z)):
            raise ValueError(f"{fn}: unexpected node ordering (need ix outer, iy, iz inner)")
        self.Fx, self.Fy, self.Fz, self.V = sh(3), sh(4), sh(5), sh(6)
        self.act = sh(7) > 0.5

    # ---- axis helpers ----
    def ix(self, v): return int(np.abs(self.x - v).argmin())
    def iy(self, v): return int(np.abs(self.y - v).argmin())
    def iz(self, v): return int(np.abs(self.z - v).argmin())

    def r2d(self):
        """max(|x|,|z|) on the (ix, iz) plane."""
        return np.maximum(np.abs(self.x)[:, None], np.abs(self.z)[None, :])


class StripView:
    """A weighting map re-expressed in (t, y, s): t = coordinate ACROSS the strip, s = ALONG the strip.
    Top strips: t = x, s = z.  Bottom strips: t = z, s = x (arrays transposed so the first axis is t)."""

    def __init__(self, M, plane, k):
        self.M, self.plane, self.k = M, plane, k
        self.c = STRIP_CENTRES[k]
        if plane == "top":
            self.t, self.s = M.x, M.z
            tr = lambda a: a
        else:
            self.t, self.s = M.z, M.x
            tr = lambda a: np.transpose(a, (2, 1, 0))
        self.y = M.y
        self.Vw, self.Ey, self.act = tr(M.V), tr(M.Fy), tr(M.act)
        self.Et = tr(M.Fx if plane == "top" else M.Fz)   # transverse (across strip) component
        self.Es = tr(M.Fz if plane == "top" else M.Fx)   # along-strip component

    def it(self, v): return int(np.abs(self.t - v).argmin())
    def is_(self, v): return int(np.abs(self.s - v).argmin())
    def iy(self, v): return int(np.abs(self.y - v).argmin())


def region_masks_2d(t, s, c):
    """Boolean masks on the (t, s) plane for a strip centred at t = c."""
    T, S = np.meshgrid(t, s, indexing="ij")
    dt, ds = np.abs(T - c), np.abs(S)
    return {
        "centre_line": (dt < 0.5) & (ds >= 1.3) & (ds <= 3.5),
        "strip_edge_band": np.abs(dt - STRIP_HALF) < 0.4,
        "tail": dt > 2.5,
        "strip_ends": (ds > 3.5) & (dt < STRIP_HALF),
        "spacer_zone": (np.abs(T) < 1.5) & (ds < 1.5),
    }


def drift_regions(x, z):
    r = np.maximum(np.abs(x)[:, None], np.abs(z)[None, :])
    return {"bulk": (r > 1.5) & (r < 3.5), "spacer_zone": r <= 1.5, "edge_band": r >= 4.0, "all_active": np.ones_like(r, bool)}


def crossing(u, p, thr):
    """First |u| (moving outwards from the centre) where p falls below thr; linear interpolation. nan if never."""
    for i in range(1, len(u)):
        if p[i - 1] >= thr > p[i]:
            return u[i - 1] + (u[i] - u[i - 1]) * (p[i - 1] - thr) / (p[i - 1] - p[i])
    return float("nan")


def sym_avg(u, f, d):
    """Average of f at +d and -d (linear interpolation on axis u)."""
    return 0.5 * (np.interp(d, u, f) + np.interp(-d, u, f))


def find_maps(directory, prefix):
    """Return {'drift': path|None, ('top'|'bottom', k): path, ('top'|'bottom','plane'): path} for what exists."""
    out = {}
    p = os.path.join(directory, f"{prefix}_drift_field_XYZ.dat")
    out["drift"] = p if os.path.exists(p) else None
    for plane in ("top", "bottom"):
        for k in (1, 2, 3):
            p = os.path.join(directory, f"{prefix}_weighting_{plane}_strip{k}_XYZ.dat")
            if os.path.exists(p): out[(plane, k)] = p
        p = os.path.join(directory, f"{prefix}_weighting_{plane}_plane_XYZ.dat")
        if os.path.exists(p): out[(plane, "plane")] = p
    return out


def load_gas_table(fn):
    """CSV from gas_table.cc: E[V/cm], alpha[1/cm], eta[1/cm], v[cm/ns]. Returns dict of arrays or None."""
    if not fn or not os.path.exists(fn): return None
    d = np.loadtxt(fn, delimiter=",", skiprows=1)
    return {"E": d[:, 0], "alpha": d[:, 1], "eta": d[:, 2], "v": d[:, 3]}
