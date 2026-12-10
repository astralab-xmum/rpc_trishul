"""Field-map reader for the strip-layout study (self-contained; same file format as
the neBEM / Elmer convergence studies).

Map files: one node per line,  x y z Fx Fy Fz V active   (cm, 1/cm, -),
ordered ix (outer), iy, iz (inner) on the 101 x 21 x 101 RPCGrid mesh.
Top strips run along z and are spaced along x, so for a top strip
t (across the strip) = x and s (along the strip) = z.
"""
import numpy as np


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
        if not (np.allclose(sh(0)[:, 0, 0], self.x) and np.allclose(sh(2)[0, 0, :], self.z)):
            raise ValueError(f"{fn}: unexpected node ordering (need ix outer, iy, iz inner)")
        self.Fx, self.Fy, self.Fz, self.V = sh(3), sh(4), sh(5), sh(6)
        self.act = sh(7) > 0.5


class TopStrip:
    """Weighting map of one TOP strip in strip coordinates (t = x, s = z)."""

    def __init__(self, M, centre):
        self.c = centre
        self.t, self.s, self.y = M.x, M.z, M.y
        self.Vw, self.Ey, self.act = M.V, M.Fy, M.act

    @classmethod
    def mirrored(cls, other, centre):
        """Strip k' = mirror image (t -> -t) of another strip; used when strip 3 was not solved."""
        o = cls.__new__(cls)
        o.c = centre
        o.t, o.s, o.y = other.t, other.s, other.y
        o.Vw, o.Ey, o.act = other.Vw[::-1], other.Ey[::-1], other.act[::-1]
        return o

    def iy(self, v): return int(np.abs(self.y - v).argmin())
    def is_(self, v): return int(np.abs(self.s - v).argmin())
