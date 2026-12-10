#!/usr/bin/env python3
"""Bring case folders of any method into the common layout and fill in the missing strips.

    python3 common/complete_cases.py --method nebem [--source DIR] [--force] [IDs]

Works for the three methods (nebem | elmer | paraplate). For every case ID (default: every row of
cases.csv that has maps):

 1. Finds the case: cases/<method>/case_<ID>/, or cases/<method>/<ID>/ (a folder copied by hand, which is
    renamed to case_<ID>), or <source>/<ID>/ or <source>/case_<ID>/ (e.g. a folder of earlier
    runs). Maps that are symbolic links are followed; a broken link is reported.
 2. Checks the solved maps <Prefix>_weighting_top_strip<k>_XYZ.dat, k = 1 .. (N+1)/2, in the case folder
    or in a solve_e<size>/ subfolder (as written by nebem/run_case.sh). The subfolder of the selected
    element size (variant.json) is used and linked into the case folder; sizes are never mixed.
 3. Writes RPCGeom.hh for the case (inputs/RPCGeom.hh with N, width, gap of cases.csv) if it is missing,
    and checks an existing one against cases.csv.
 4. Writes mesh_settings.txt if missing (neBEM: element size from elem_selected.txt / variant.json).
 5. Runs common/symmetrize_maps.py: the missing top strips (mirror x -> -x) and all bottom strips
    (90 deg rotation + y mirror), so step3 finds every electrode. Existing files are kept unless --force.
 6. Runs the common quality check on the centre strip (symcheck.txt, .sym_warning).
"""
import argparse, glob, json, os, re, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import cases as C

PREFIX = {"nebem": "neBEM", "elmer": "Elmer", "paraplate": "ParaPlate"}


def solved_set(folder, pre, half, prefer=None):
    """Folder holding a full set of solved top-strip maps 1..half: the folder itself or one of its
    solve_e<size>/ subfolders (as written by nebem/run_case.sh). The subfolder of the
    selected element size (variant.json / elem_selected.txt) is preferred; element sizes are never
    mixed between strips. Returns (folder, element size or None) or (None, None)."""
    full = lambda f: all(os.path.exists(os.path.join(f, f"{pre}_weighting_top_strip{k}_XYZ.dat")) for k in range(1, half + 1))
    subs = sorted(glob.glob(os.path.join(folder, "solve_e*")))
    if prefer is not None:
        subs.sort(key=lambda f: abs(float(f.rsplit("solve_e", 1)[1]) - float(prefer)) > 1e-9)
    for f in subs:
        if os.path.isdir(f) and full(f):
            return f, f.rsplit("solve_e", 1)[1]
    if full(folder):
        return folder, None
    return None, None


def selected_elem(*folders):
    for f in folders:
        if not f:
            continue
        f1, f2 = os.path.join(f, "elem_selected.txt"), os.path.join(f, "variant.json")
        if os.path.exists(f1):
            return open(f1).read().strip()
        if os.path.exists(f2):
            v = json.load(open(f2)).get("rpc_elem_cm")
            if v is not None:
                return f"{v:g}"
    return None


def write(fn, text):
    """Write a small record file; a symbolic link (folder copied with cp -s) is replaced, not followed."""
    if os.path.islink(fn):
        os.remove(fn)
    with open(fn, "w") as fh:
        fh.write(text)


def header_nwg(fn):
    t = open(fn).read()
    get = lambda name, ty="double": float(re.search(rf"constexpr\s+{ty}\s+{name}\s*=\s*([^;]+);", t).group(1))
    return int(get("nStrips", "int")), get("stripWidth"), get("stripGap")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", required=True, choices=sorted(PREFIX))
    ap.add_argument("--source", default=None, help="folder holding <ID>/ or case_<ID>/ with solved maps")
    ap.add_argument("--force", action="store_true", help="rewrite mirrored/rotated maps that already exist")
    ap.add_argument("--py", default=sys.executable)
    ap.add_argument("ids", nargs="*")
    a = ap.parse_args()
    pre = PREFIX[a.method]
    base = os.path.join(ROOT, "cases", a.method)
    os.makedirs(base, exist_ok=True)
    tol = os.environ.get("SYM_TOL", "0.005"); vmin = os.environ.get("VW_MIN", "-0.02"); vmax = os.environ.get("VW_MAX", "1.02")
    for cid, n, w, g in C.load():
        if a.ids and cid not in a.ids:
            continue
        half = (n + 1) // 2
        d = os.path.join(base, f"case_{cid}")
        loose = os.path.join(base, cid)
        if not os.path.isdir(d) and os.path.isdir(loose):
            os.rename(loose, d); print(f"{cid}: renamed cases/{a.method}/{cid} -> case_{cid}")
        src = None
        if a.source:
            for cand in (os.path.join(a.source, cid), os.path.join(a.source, f"case_{cid}")):
                if os.path.isdir(cand):
                    src = cand
        if not os.path.isdir(d) and src is None:
            if a.ids:
                print(f"{cid}: no case folder (cases/{a.method}/case_{cid}) and nothing in --source")
            continue
        os.makedirs(d, exist_ok=True)
        # ---- 1/2: solved maps: in the case folder, in a solve_e<size>/ subfolder, or in the source
        problems = []
        elem = selected_elem(d, src)
        sset, selem = solved_set(d, pre, half, elem)
        if sset is None and src:
            sset, selem = solved_set(src, pre, half, elem)
        if selem is not None and elem is not None and abs(float(selem) - float(elem)) > 1e-9:
            print(f"{cid}: note: no full set at the selected RPC_ELEM {elem}; using solve_e{selem}")
        if selem is not None:
            elem = selem
        for k in range(1, n + 1):          # link every solved map (1..half required, the rest if present)
            fn = os.path.join(d, f"{pre}_weighting_top_strip{k}_XYZ.dat")
            if sset is not None and os.path.realpath(sset) != os.path.realpath(d):
                s = os.path.join(sset, os.path.basename(fn))
                if k > half and not os.path.exists(s):
                    continue
                if os.path.lexists(fn):
                    os.remove(fn)
                inside = os.path.realpath(sset).startswith(os.path.realpath(d) + os.sep)
                os.symlink(os.path.relpath(s, d) if inside else os.path.realpath(s), fn)
            if k > half:
                continue
            if os.path.islink(fn) and not os.path.exists(fn):
                problems.append(f"{os.path.basename(fn)} is a broken link -> {os.readlink(fn)} "
                                f"(copy the case with 'cp -rL' or use --source)")
            elif not os.path.exists(fn):
                problems.append(f"{os.path.basename(fn)} missing")
        if problems:
            print(f"{cid}: NOT complete-able: " + "; ".join(problems)); continue
        # ---- 3: header
        hh = os.path.join(d, "RPCGeom.hh")
        if not os.path.exists(hh):
            for cand in ([os.path.join(src, "RPCGeom.hh"), os.path.join(src, "src", "RPCGeom.hh")] if src else []) + [os.path.join(d, "src", "RPCGeom.hh")]:
                if os.path.exists(cand):
                    shutil.copy(cand, hh); break
            else:
                C.patch(os.path.join(ROOT, "inputs", "RPCGeom.hh"), hh, n, w, g)
        nn, ww, gg = header_nwg(hh)
        if nn != n or abs(ww - w) > 1e-6 or abs(gg - g) > 1e-6:
            print(f"{cid}: RPCGeom.hh has N={nn}, w={ww}, g={gg} but cases.csv says N={n}, w={w}, g={g}: skipped"); continue
        # ---- 4: mesh record
        ms = os.path.join(d, "mesh_settings.txt")
        if not os.path.exists(ms):
            note = f"{pre}"
            if a.method == "nebem":
                note = f"neBEM prod: RPC_ELEM={elem}" if elem else "neBEM prod: RPC_ELEM unknown"
            write(ms, note + (f" (maps from {sset})" if sset else "") + "\n")
        if a.method == "nebem" and elem:
            write(os.path.join(d, "elem_selected.txt"), f"{elem}\n")
        # ---- 5: symmetry completion
        need = [os.path.join(d, f"{pre}_weighting_{pl}_strip{k}_XYZ.dat") for pl in ("top", "bottom") for k in range(1, n + 1)
                if not (pl == "top" and k <= half)]
        if a.force or not all(os.path.exists(f) for f in need):
            r = subprocess.run([a.py, os.path.join(HERE, "symmetrize_maps.py"), "--dir", d, "--prefix", pre, "--n", str(n)] + (["--force"] if a.force else []),
                               capture_output=True, text=True)
            write(os.path.join(d, "symmetrize.log"), r.stdout + r.stderr)
            if r.returncode != 0:
                print(f"{cid}: symmetrize failed, see {d}/symmetrize.log"); continue
            nw = r.stdout.count("wrote")
        else:
            nw = 0
        write(os.path.join(d, ".done_sym"), "")
        # ---- 6: common quality check
        r = subprocess.run([a.py, os.path.join(HERE, "symcheck.py"), os.path.join(d, f"{pre}_weighting_top_strip{half}_XYZ.dat"),
                            "--tol", tol, "--vmin", vmin, "--vmax", vmax], capture_output=True, text=True)
        ok = "PASS" if r.returncode == 0 else "FAIL"
        write(os.path.join(d, "symcheck.txt"),
              f"{pre} centre strip {half} (complete_cases): mirror_t mirror_s Vw_min Vw_max score = {r.stdout.strip()}  {ok}\n")
        if ok == "PASS" and os.path.lexists(os.path.join(d, ".sym_warning")):
            os.remove(os.path.join(d, ".sym_warning"))
        if ok == "FAIL":
            write(os.path.join(d, ".sym_warning"), "")
        print(f"{cid}: {n} strips, {half} solved, {nw} maps written by symmetry; centre-strip check {r.stdout.strip()} {ok}")


if __name__ == "__main__":
    main()
