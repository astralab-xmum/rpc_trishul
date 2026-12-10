#!/usr/bin/env python3
"""Case table shared by the neBEM and Elmer runs (cases.csv) and header patching.

  python3 cases.py list  [IDs]            -> lines "id n width gap hEdge"   (hEdge = Elmer strip-edge mesh size)
  python3 cases.py patch IN.hh OUT.hh n w g  -> RPCGeom.hh copy with nStrips / stripWidth / stripGap replaced
  python3 cases.py table                  -> readable table

Rules checked for every case: N odd, N*w + (N-1)*g = 8.8 cm, w > 0, g > 0.
Elmer hEdge rule: E_HEDGE_MAX (0.07) for gaps >= 0.2 cm, gap/3 for narrower gaps.
"""
import csv, os, re, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
COVERAGE = 8.8


def load(path=None):
    path = path or os.environ.get("CASES_FILE", os.path.join(ROOT, "cases.csv"))
    rows = [r for r in csv.reader(l for l in open(path) if l.strip() and not l.lstrip().startswith("#"))]
    out = []
    for r in rows[1:]:
        cid, n, w, g = r[0].strip(), int(r[1]), float(r[2]), float(r[3])
        if n % 2 == 0 or n < 1:
            sys.exit(f"cases.csv: {cid}: N must be odd (got {n})")
        if w <= 0 or g <= 0 or abs(n * w + (n - 1) * g - COVERAGE) > 1e-4:
            sys.exit(f"cases.csv: {cid}: {n}*{w} + {n-1}*{g} = {n*w+(n-1)*g:.4f} cm, must be {COVERAGE} cm")
        out.append((cid, n, w, g))
    return out


def hedge(g):
    hmax = float(os.environ.get("E_HEDGE_MAX", "0.07"))
    return hmax if g >= 0.2 - 1e-9 else round(g / 3, 4)


def patch(src, dst, n, w, g):
    t = open(src).read()
    for pat, val in ((r'(constexpr\s+int\s+nStrips\s*=\s*)[^;]+;', f"{int(n)}"),
                     (r'(constexpr\s+double\s+stripWidth\s*=\s*)[^;]+;', f"{w:.6f}"),
                     (r'(constexpr\s+double\s+stripGap\s*=\s*)[^;]+;', f"{g:.6f}")):
        t, k = re.subn(pat, rf'\g<1>{val};', t)
        if k != 1:
            sys.exit(f"patch: {pat} not found exactly once in {src}")
    open(dst, "w").write(t)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "table"
    if cmd == "patch":
        patch(sys.argv[2], sys.argv[3], int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]))
    elif cmd == "list":
        want = set(sys.argv[2:])
        for cid, n, w, g in load():
            if not want or cid in want:
                print(cid, n, f"{w:.6f}", f"{g:.6f}", hedge(g))
    else:
        for cid, n, w, g in load():
            print(f"{cid}: N={n:2d}  width {w:.3f}  gap {g:.3f}  pitch {w+g:.3f}  centre strip {(n+1)//2}  "
                  f"top-strip solves {(n+1)//2}  Elmer hEdge {hedge(g)}")
