"""Feature extraction for the drift / weighting maps. Every function returns plain dicts of floats (+ arrays for plots).
Feature IDs: D = drift field, W = weighting field."""
import numpy as np
from rpcio import (Map, StripView, STRIP_CENTRES, STRIP_HALF, GAS_HALF, SPACER_HALF,
                   region_masks_2d, drift_regions, crossing, sym_avg)

S0 = 2.2          # cm, probe coordinate away from the central spacer and the strip ends


def _mean(a): return float(np.mean(a)) if np.size(a) else float("nan")


# =============================================================== DRIFT ===============================================================
def drift_features(M, hv=12000.0, eps_glass=7.0, d_gas=0.2, d_glass=0.3, gas=None):
    f, prof = {}, {}
    reg = drift_regions(M.x, M.z)
    bulk = reg["bulk"] & M.act[:, M.iy(0), :]
    iy0 = M.iy(0.0)
    Eb = _mean(M.Fy[:, iy0, :][bulk])
    f["D1 Ey_bulk_mid [V/cm]"] = Eb
    f["D1 Ey_expected [V/cm]"] = -hv / (d_gas + 2 * d_glass / eps_glass)
    f["D1 Ey_bulk_vs_expected [%]"] = 100 * (Eb / f["D1 Ey_expected [V/cm]"] - 1)
    f["D2 Ey_uniformity_rms [%]"] = 100 * float(np.std(M.Fy[:, iy0, :][bulk])) / abs(Eb)
    ey_y = np.array([_mean(M.Fy[:, i, :][bulk]) for i in range(len(M.y))])
    f["D2 Ey_variation_across_gap [%]"] = 100 * (ey_y.max() - ey_y.min()) / abs(Eb)
    v_y = np.array([_mean(M.V[:, i, :][bulk]) for i in range(len(M.y))])
    slope, icpt = np.polyfit(M.y, v_y, 1)
    f["D3 V_mid_bulk [V]"] = float(icpt)
    f["D3 V_mid_minus_HV/2 [V]"] = float(icpt - hv / 2)
    f["D3 Ey_from_V_slope [V/cm]"] = float(-slope)
    f["D3 E_vs_V_consistency [%]"] = 100 * (Eb / (-slope) - 1)
    f["D3 V_linearity_resid_rms [V]"] = float(np.sqrt(np.mean((v_y - (slope * M.y + icpt)) ** 2)))
    # transverse field in the bulk
    f["D6 |Ex|,|Ez|_max_bulk / |Ey| [%]"] = 100 * float(max(np.abs(M.Fx[:, iy0, :][bulk]).max(), np.abs(M.Fz[:, iy0, :][bulk]).max())) / abs(Eb)
    # edge roll-off (mid-gap), x-profile at z = S0 and z-profile at x = S0, both sides averaged
    px = M.Fy[:, iy0, M.iz(S0)] / Eb
    pz = M.Fy[M.ix(S0), iy0, :] / Eb
    for name, u, p in (("x", M.x, px), ("z", M.z, pz)):
        up = np.abs(u[u >= 0]); pp = 0.5 * (p[u >= 0] + p[u <= 0][::-1]) if len(u[u >= 0]) == len(u[u <= 0]) else p[u >= 0]
        for thr in (0.99, 0.95, 0.90):
            f[f"D4 edge_{name}{int(thr*100)} [cm]"] = crossing(up, pp, thr)
        f[f"D4 Ey/Ebulk at |{name}|=4.5 [-]"] = float(np.interp(4.5, up, pp))
        f[f"D4 Ey/Ebulk at |{name}|=5.0 [-]"] = float(np.interp(5.0, up, pp))
    prof["y"], prof["V_y"], prof["Ey_y"] = M.y, v_y, ey_y
    prof["x"], prof["Ey_x"] = M.x, px
    prof["z"], prof["Ey_z"] = M.z, pz
    # central-spacer perturbation along x at z = 0 (all nodes, active or not)
    ps = M.Fy[:, iy0, M.iz(0.0)] / Eb
    for d in (0.0, 0.3, SPACER_HALF, 0.8, 1.1, 1.5, 2.0):
        f[f"D5 Ey/Ebulk at x={d:.2f},z=0 [-]"] = float(np.interp(d, M.x, ps))
    prof["Ey_x_through_spacer"] = ps
    # symmetry residuals (active nodes)
    m3 = M.act
    for nm, flip in (("x", lambda a: a[::-1]), ("z", lambda a: a[:, :, ::-1])):
        both = m3 & flip(m3)
        f[f"D8 mirror_{nm} Ey rms [%]"] = 100 * float(np.sqrt(np.mean((M.Fy - flip(M.Fy))[both] ** 2))) / abs(Eb)
        f[f"D8 mirror_{nm} V rms [V]"] = float(np.sqrt(np.mean((M.V - flip(M.V))[both] ** 2)))
    # gain proxy
    if gas is not None:
        lnG = ln_gain_map(M, gas)
        lb = _mean(lnG[reg["bulk"]])
        f["D10 lnG_bulk [-]"] = lb
        f["D10 G_bulk [-]"] = float(np.exp(lb))
        prof["lnG_x"] = lnG[:, M.iz(S0)]
        for xe in (4.0, 4.4):
            f[f"D10 lnG(|x|={xe})/lnG_bulk [-]"] = float(np.interp(xe, M.x[M.x >= 0], 0.5 * (lnG[M.x >= 0, M.iz(S0)] + lnG[M.x <= 0, M.iz(S0)][::-1]))) / lb
    return f, prof


def ln_gain_map(M, gas):
    """ln G(x,z) = integral over the gap of alpha_eff(|E|) dy (trapezoid on the y nodes)."""
    E = np.sqrt(M.Fx ** 2 + M.Fy ** 2 + M.Fz ** 2)
    a = np.interp(E, gas["E"], gas["alpha"] - gas["eta"])
    return np.trapezoid(a, M.y, axis=1)


# ============================================================= WEIGHTING =============================================================
def strip_features(V: StripView):
    f, prof = {}, {}
    c = V.c
    iy_lo, iy0, iy_hi = 0, V.iy(0.0), len(V.y) - 1
    reg = region_masks_2d(V.t, V.s, c)
    cl = reg["centre_line"] & V.act[:, iy0, :]
    if cl.sum() == 0:
        return f, prof
    vw_y = np.array([_mean(V.Vw[:, i, :][cl]) for i in range(len(V.y))])
    ey_y = np.array([_mean(V.Ey[:, i, :][cl]) for i in range(len(V.y))])
    f["W1 Vw(y=-0.1) centre-line"] = vw_y[iy_lo]
    f["W1 Vw(y=0) centre-line"] = vw_y[iy0]
    f["W1 Vw(y=+0.1) centre-line"] = vw_y[iy_hi]
    sl, ic = np.polyfit(V.y, vw_y, 1)
    f["W1 Vw(y) nonlinearity rms"] = float(np.sqrt(np.mean((vw_y - (sl * V.y + ic)) ** 2)))
    f["W2 Ew,y(mid-gap) centre-line [1/cm]"] = ey_y[iy0]
    f["W2 Ew,y consistency with -dVw/dy [%]"] = 100 * (ey_y[iy0] / (-sl) - 1) if sl != 0 else float("nan")
    f["W3 dW = Vw(+0.1)-Vw(-0.1)"] = vw_y[iy_hi] - vw_y[iy_lo]
    # W4 transverse profile at s = +-S0 (mean of both), mid-gap
    sel = [V.is_(S0), V.is_(-S0)]
    vt = np.mean([V.Vw[:, iy0, i] for i in sel], axis=0)
    ey_t = np.mean([V.Ey[:, iy0, i] for i in sel], axis=0)
    prof["t"], prof["Vw_t"], prof["Ey_t"] = V.t, vt, ey_t
    for d in (0.0, 0.5, 1.0, STRIP_HALF, 2.0, 2.5, 3.0, 4.0):
        f[f"W4 Vw(t-c=+-{d:.1f}) mid-gap"] = float(0.5 * (np.interp(c + d, V.t, vt) + np.interp(c - d, V.t, vt)))
    pk = f["W4 Vw(t-c=+-0.0) mid-gap"]
    for frac in (0.5, 0.1):
        right = crossing(V.t[V.t >= c] - c, vt[V.t >= c] / pk, frac)
        left = crossing(c - V.t[V.t <= c][::-1], vt[V.t <= c][::-1] / pk, frac)
        f[f"W4 width at {int(frac*100)}% of peak [cm]"] = right + left
    # W7 along-strip profile at the strip centre line (|t-c|<0.15)
    ct = np.abs(V.t - c) < 0.15
    vs = np.mean(V.Vw[ct, iy0, :], axis=0)
    es = np.mean(V.Ey[ct, iy0, :], axis=0)
    prof["s"], prof["Vw_s"], prof["Ey_s"] = V.s, vs, es
    plateau = 0.5 * (np.interp(S0, V.s, es) + np.interp(-S0, V.s, es))
    for sv in (0.0, 1.0, 2.0, 3.0, 4.0, 4.5):
        f[f"W7 Ew,y/plateau at |s|={sv:.1f}"] = float(0.5 * (np.interp(sv, V.s, es) + np.interp(-sv, V.s, es)) / plateau)
    # W9 range
    g = V.Vw[V.act]
    f["W9 Vw min in gas"], f["W9 Vw max in gas"] = float(g.min()), float(g.max())
    # W8 symmetry (s -> -s, and t -> -t about c for the central strip)
    for nm, flip in (("s", lambda a: a[:, :, ::-1]),) + ((("t", lambda a: a[::-1]),) if c == 0 else ()):
        both = V.act & flip(V.act)
        f[f"W8 mirror_{nm} Vw rms"] = float(np.sqrt(np.mean((V.Vw - flip(V.Vw))[both] ** 2)))
    return f, prof


def coupling_and_sharing(views, plane_dw=None):
    """views: {1: StripView, 2:..., 3:...} of ONE plane. Returns coupling matrix, charge-sharing arrays and summary."""
    ks = sorted(views)
    V0 = views[ks[0]]
    iy0 = V0.iy(0.0)
    out, arr = {}, {}
    # W5 coupling: Vw_j at centre of strip k, mid-gap, s = +-S0
    Cm = np.zeros((len(ks), len(ks)))
    for a, j in enumerate(ks):
        for b, k in enumerate(ks):
            v = views[j]
            sel = [v.is_(S0), v.is_(-S0)]
            Cm[a, b] = np.mean([v.Vw[v.it(STRIP_CENTRES[k]), iy0, i] for i in sel])
    arr["coupling"] = Cm
    out["W5 diag mean Vw"] = float(np.mean(np.diag(Cm)))
    off = Cm[~np.eye(len(ks), dtype=bool)]
    out["W5 offdiag max Vw"] = float(off.max())
    out["W5 offdiag adjacent (1-2) Vw"] = float(0.5 * (Cm[0, 1] + Cm[1, 0])) if len(ks) > 1 else float("nan")
    out["W5 sum_of_strips at centre of strip 2"] = float(Cm[:, 1].sum()) if len(ks) > 1 else float("nan")
    # W6 charge sharing: dW_j(t) = Vw_j(t, +0.1) - Vw_j(t, -0.1) at s = +-S0
    t = V0.t
    dW = np.zeros((len(ks), len(t)))
    for a, j in enumerate(ks):
        v = views[j]
        sel = [v.is_(S0), v.is_(-S0)]
        dW[a] = np.mean([v.Vw[:, -1, i] - v.Vw[:, 0, i] for i in sel], axis=0)
    tot = dW.sum(axis=0)
    share = dW / tot
    cen = (np.array([STRIP_CENTRES[k] for k in ks])[:, None] * dW).sum(axis=0) / tot
    arr.update({"t": t, "dW": dW, "share": share, "centroid": cen, "sumdW": tot})
    for tv in (0.0, 1.0, 1.5, 2.0):
        out[f"W6 share of strip 2 at t={tv:.1f}"] = float(np.interp(tv, t, share[1])) if len(ks) > 1 else float("nan")
    m = np.abs(t) <= 1.5   # linear response region between strip centres 1-2-3 limited to |t| < 4.5 -> use |t|<=1.5 around strip 2
    out["W6 sum dW at t=0"] = float(np.interp(0.0, t, tot))
    out["W6 sum dW / dW(strip 2) at t=0"] = float(np.interp(0.0, t, tot) / np.interp(0.0, t, dW[1])) if len(ks) > 1 else float("nan")
    inner = np.abs(t) <= 4.0
    out["W6 centroid rms error |t|<=4 [cm]"] = float(np.sqrt(np.mean((cen[inner] - t[inner]) ** 2)))
    out["W6 centroid error at t=1.5 [cm]"] = float(np.interp(1.5, t, cen) - 1.5)
    return out, arr


# ============================================================ PAIRWISE ===============================================================
def pair_table_drift(A, B):
    """Region-resolved differences B - A of Ey and V (all nodes active in both)."""
    rows = []
    reg = drift_regions(A.x, A.z)
    both = A.act & B.act
    scale = {"Ey": np.percentile(np.abs(A.Fy[A.act]), 99), "V": np.percentile(np.abs(A.V[A.act]), 99)}
    for rname, m2 in reg.items():
        m = both & m2[:, None, :]
        for q, fa, fb in (("Ey", A.Fy, B.Fy), ("V", A.V, B.V)):
            d = (fb - fa)[m]
            if d.size == 0: continue
            rows.append({"region": rname, "quantity": q, "n": int(d.size), "mean_diff": float(d.mean()), "rms_diff": float(np.sqrt(np.mean(d ** 2))),
                         "max_abs_diff": float(np.abs(d).max()), "rms_%_of_ref": 100 * float(np.sqrt(np.mean(d ** 2))) / scale[q],
                         "max_%_of_ref": 100 * float(np.abs(d).max()) / scale[q]})
    return rows


def pair_table_strip(VA, VB):
    rows = []
    reg = region_masks_2d(VA.t, VA.s, VA.c)
    both = VA.act & VB.act
    scale = {"Ew,y": np.percentile(np.abs(VA.Ey[VA.act]), 99), "Vw": np.percentile(np.abs(VA.Vw[VA.act]), 99)}
    for rname, m2 in reg.items():
        m = both & m2[:, None, :]
        for q, fa, fb in (("Ew,y", VA.Ey, VB.Ey), ("Vw", VA.Vw, VB.Vw)):
            d = (fb - fa)[m]
            if d.size == 0: continue
            rows.append({"region": rname, "quantity": q, "n": int(d.size), "mean_diff": float(d.mean()), "rms_diff": float(np.sqrt(np.mean(d ** 2))),
                         "max_abs_diff": float(np.abs(d).max()), "rms_%_of_ref": 100 * float(np.sqrt(np.mean(d ** 2))) / scale[q],
                         "max_%_of_ref": 100 * float(np.abs(d).max()) / scale[q]})
    return rows
