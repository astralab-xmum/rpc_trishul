"""Fourier-space solution of the layered slab (ParaPlate boundary conditions) and the dielectric-gap correction."""
import os as _os
# repository root (folder with CITATION.cff) and data folder ($RPC_DATA, default <repo>/data)
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _HERE
while not _os.path.isfile(_os.path.join(_REPO, "CITATION.cff")) and _os.path.dirname(_REPO) != _REPO:
    _REPO = _os.path.dirname(_REPO)
DATA = _os.environ.get("RPC_DATA", _os.path.join(_REPO, "data"))
import numpy as np
dCu, dMy, dGr, dGl, dGas = 0.005, 0.010, 0.002, 0.300, 0.200
LAYERS = [(dMy,3.1),(dGr,1.0),(dGl,7.0),(dGas,1.0),(dGl,7.0),(dGr,1.0),(dMy,3.1)]  # bottom -> top
def transfer(k):
    """Return T(k,y) at the two gas boundaries: potential there for unit Fourier amplitude on the top plane."""
    k = np.atleast_1d(k).astype(float)
    V = np.zeros_like(k); D = np.ones_like(k)          # D = eps dV/dy, V=0 at bottom plane
    out = {}
    y = 0.0
    for i,(d,eps) in enumerate(LAYERS):
        if i == 3: out['lo'] = V.copy()
        c, s = np.cosh(k*d), np.sinh(k*d)
        V, D = V*c + D/(eps*k)*s, V*eps*k*s + D*c
        if i == 3: out['hi'] = V.copy()
    return out['hi']/V, out['lo']/V                    # normalised by the top-plane potential
def kernel(x, kmax=400, nk=40000):
    k = np.linspace(1e-6, kmax, nk); th, tl = transfer(k); K = th - tl
    # K(x) = (1/pi) int_0^inf K(k) cos(kx) dk ; integrand decays like exp(-k*0.31)
    return np.array([np.trapezoid(K*np.cos(k*xx), k)/np.pi for xx in np.atleast_1d(x)])
def strip_response(xs, w):
    """ParaPlate-type dVw of a strip of width w held at 1 in an otherwise grounded plane (2D)."""
    k = np.linspace(1e-6, 400, 40000); th, tl = transfer(k); K = th - tl
    F = 2*np.sin(k*w/2)/k                       # Fourier transform of the strip indicator
    return np.array([np.trapezoid(K*F*np.cos(k*x), k)/np.pi for x in xs])
def gap_correction(xs, w, g, phi=None, npts=201):
    """Response at the gas of the potential phi(s) (s in [0,1] across a gap, from the hit strip to the neighbour)
    in the two gaps adjacent to the hit strip. Default phi: linear 1 -> 0."""
    s = np.linspace(0, 1, npts); ph = (1 - s) if phi is None else phi(s)
    corr = np.zeros_like(xs, dtype=float)
    for side in (1, -1):
        xg = side*(w/2 + s*g)
        Kx = kernel_cache(xs[:,None] - xg[None,:])
        corr += np.trapezoid(ph[None,:]*Kx, s, axis=1)*g
    return corr
_kx = np.linspace(-12, 12, 4801); _kv = None
def kernel_cache(X):
    global _kv
    if _kv is None: _kv = kernel(_kx[_kx >= 0]); 
    xx = _kx[_kx >= 0]
    return np.interp(np.abs(X), xx, _kv)
