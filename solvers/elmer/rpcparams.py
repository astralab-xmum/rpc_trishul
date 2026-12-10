#!/usr/bin/env python3
"""Read the numeric constants from RPCGeom.hh / RPCGrid.hh, so the Elmer model
cannot drift away from the neBEM model.
  python3 rpcparams.py RPCGrid.hh RPCGeom.hh         -> check rpc.geo against the headers
  python3 rpcparams.py RPCGrid.hh RPCGeom.hh --flags -> prints geo switches for run_all.sh
"""
import re, sys

def load(*paths):
    P = {}
    pat = re.compile(r'constexpr\s+(?:double|int|bool)\s+(\w+)\s*=\s*([^;]+);')
    for p in paths:
        for line in open(p):
            line = line.split('//')[0]
            for name, val in pat.findall(line):
                v = val.strip()
                if v in ('true', 'false'):
                    P[name] = (v == 'true')
                else:
                    try: P[name] = float(v)
                    except ValueError: pass          # expressions: not needed
    return P

GEO_MAP = {  # rpc.geo name -> header name
    'detX': 'detectorX', 'detZ': 'detectorZ',
    'dCopper': 'dCopper', 'dMylar': 'dMylar', 'dGraphite': 'dGraphite',
    'dGlass': 'dGlass', 'dGas': 'dGas', 'dHoneycomb': 'dHoneycomb',
    'sideSpacerWidth': 'sideSpacerWidth', 'buttonWidth': 'buttonWidth'}

def check_geo(P, geo='rpc.geo'):
    G = {}
    for line in open(geo):
        line = line.split('//')[0]
        for n, v in re.findall(r'(\w+)\s*=\s*(-?[0-9.]+(?:[eE][-+]?\d+)?)\s*;', line):
            G.setdefault(n, float(v))
    bad = 0
    for g, h in GEO_MAP.items():
        if h not in P or g not in G or abs(P[h] - G[g]) > 1e-12:
            print(f'MISMATCH {g}: rpc.geo={G.get(g)}  header {h}={P.get(h)}'); bad += 1
    return bad

if __name__ == '__main__':
    P = load(*[a for a in sys.argv[1:] if not a.startswith('--')])
    if '--flags' in sys.argv:
        print(f"WG={int(P.get('weightingIncludeGraphite', True))} "
              f"WH={int(P.get('weightingIncludeHoneycomb', True))} "
              f"CS={int(P.get('useCentralSpacer', False))} "
              f"NS={int(P['nStrips'])} SW={P['stripWidth']:g} SG={P['stripGap']:g}")
        sys.exit(0)
    bad = check_geo(P)
    print('rpc.geo is consistent with the headers' if not bad else f'{bad} mismatch(es)')
    sys.exit(1 if bad else 0)
