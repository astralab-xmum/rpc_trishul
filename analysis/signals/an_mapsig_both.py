"""Field-map prediction of the paired charge difference, for the two field measures shown in the figures.

For every layout and track position: relative difference to Elmer of (i) dVw across the gas and (ii) the
avalanche-weighted field E_w,a, against the median paired hit-strip charge difference (charge.json).
Run an_charge.py first.  -> mapsig_both.json
"""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_os.chdir(_HERE)
exec(open("an_mapsig2.py").read().split("for wtype in")[0])   # layouts, positions, map loader, charge.json
data = {}
for wtype in ("dVw", "Ew_weighted"):
    res = {}
    for c in ORDER:
        n, w, g, h = L[c]; pth = paths(c)
        mp = {"elmer": load(pth["Elmer prod"]), "nebem2": load(pth["neBEM aligned"]), "paraplate": load(pth["ParaPlate"])}
        def val(d, x, z):
            if wtype == "dVw": A_ = (d["V"][:, -1, :] - d["V"][:, 0, :]).astype(float)
            else:
                wt = np.exp(aeff * (d["y"] - d["y"][-1])); wt /= wt.sum(); A_ = np.tensordot(-d["Fy"].astype(float), wt, axes=([1], [0]))
            return float(RGI((d["x"], d["z"]), A_)((x, z)))
        for p, fn in PP.items():
            x, z = fn(w, g); ve = val(mp["elmer"], x, z)
            for m in M[1:]: res.setdefault(m, []).append((100 * (val(mp[m], x, z) / ve - 1), ch[f"{c}|{p}"][m]["dqh_med"]))
    data[wtype] = res
json.dump(data, open("mapsig_both.json", "w"))
for wtype, res in data.items():
    for m, v in res.items():
        a = np.array(v); k = np.polyfit(a[:, 0], a[:, 1], 1); print(wtype, NAME[m], "slope %.3f  r %.4f" % (k[0], np.corrcoef(a[:, 0], a[:, 1])[0, 1]))
