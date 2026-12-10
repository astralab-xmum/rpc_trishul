#!/usr/bin/env python3
"""Generate Elmer .sif files + dielectrics files for the drift and weighting solves.
Body ids (= Garfield material indices):
 1 gas | 2 glass | 3 side spacer | 4 mylar | 5 honeycomb | 6 graphite (weighting dielectric) | 7 free space
Boundary ids:
 drift   : 10 bottom graphite (0 V), 11 top graphite (+HV), 99 outer box (0 V)
 weight  : 21-23 TopStrip1-3, 31-33 BottomStrip1-3, 99 outer box (0 V)
"""
import sys
from rpcparams import load
# usage: make_sif.py RPCGrid.hh RPCGeom.hh
P = load(*sys.argv[1:3])
HV = P['HV']
EPS = {1: 1.0,                      # gas
       2: P['epsGlass'],            # glass
       3: P['epsSpacer'],           # side spacer
       4: P['epsMylar'],            # mylar
       5: P['epsHoney'],            # honeycomb
       6: P['epsGraphiteWt'],       # graphite as dielectric (weighting only)
       7: 1.0}                      # free space
HEAD = '''Header
  Mesh DB "." "{mesh}"
  Results Directory "."
End
Simulation
  Max Output Level = 4
  Coordinate System = Cartesian 3D
  Coordinate Scaling = 0.01      ! mesh is in cm
  Simulation Type = Steady State
  Steady State Max Iterations = 1
  Output File = "{out}"
End
Constants
  Permittivity Of Vacuum = 8.8542e-12
End
'''
SOLVER = '''Equation 1
  Active Solvers(1) = 1
End
Solver 1
  Equation = Electrostatics
  Procedure = "StatElecSolve" "StatElecSolver"
  Variable = Potential
  Variable DOFs = 1
  Calculate Electric Field = False
  Exec Solver = Always
  Linear System Solver = Iterative
  Linear System Iterative Method = BiCGStab
  Linear System Max Iterations = 5000
  Linear System Convergence Tolerance = 1.0e-10
  Linear System Preconditioning = ILU1
  Linear System Abort Not Converged = True
  Linear System Residual Output = 25
  Steady State Convergence Tolerance = 1.0e-6
End
'''
def body_mat(ids):
    """Elmer wants Body/Material entries numbered 1..N consecutively; the mesh body
    each one applies to is given by 'Target Bodies'."""
    s = ''
    for k, i in enumerate(ids, 1):
        s += f'Body {k}\n  Target Bodies(1) = {i}\n  Equation = 1\n  Material = {k}\nEnd\n'
        s += f'Material {k}\n  Relative Permittivity = {EPS[i]}\nEnd\n'
    return s
def bc(n, tag, val):
    return f'Boundary Condition {n}\n  Target Boundaries(1) = {tag}\n  Potential = {val}\nEnd\n'

def write(name, text):
    open(name, 'w').write(text); print('wrote', name)

def dielectrics(name):
    # Garfield ComponentElmer: number of materials, then "index  epsilon".
    # ALL indices 1..7 are listed (the largest body id must not exceed the count).
    write(name, '7\n' + ''.join(f'{i} {EPS[i]}\n' for i in range(1, 8)))

drift_ids  = [1, 2, 3, 7]
weight_ids = [1, 2, 3, 4, 5, 6, 7]

# ---- drift ----
t = HEAD.format(mesh='mesh_drift', out='drift.result') + body_mat(drift_ids) + SOLVER
t += bc(1, 10, 0.0) + bc(2, 11, HV) + bc(3, 99, 0.0)
write('drift.sif', t)
dielectrics('dielectrics_drift.dat')

# ---- weighting: one solve per strip, all other strips 0 V ----
labels = [(f'TopStrip{k}', 20 + k) for k in (1, 2, 3)] + [(f'BottomStrip{k}', 30 + k) for k in (1, 2, 3)]
for lab, _ in labels:
    t = HEAD.format(mesh='mesh_weight', out=f'weight_{lab}.result') + body_mat(weight_ids) + SOLVER
    for n, (l2, tag) in enumerate(labels, 1):
        t += bc(n, tag, 1.0 if l2 == lab else 0.0)
    t += bc(len(labels) + 1, 99, 0.0)
    write(f'weight_{lab}.sif', t)
dielectrics('dielectrics_weight.dat')
