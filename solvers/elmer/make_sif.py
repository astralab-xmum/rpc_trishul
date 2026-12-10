#!/usr/bin/env python3
"""Generate Elmer .sif files + dielectrics files for the drift and weighting solves.
Body ids (= Garfield material indices):
 1 gas | 2 glass | 3 side spacer | 4 mylar | 5 honeycomb | 6 graphite (weighting dielectric) | 7 free space
Boundary ids:
 drift   : 10 bottom graphite (0 V), 11 top graphite (+HV), 99 outer box (0 V)
 weight  : 21.. TopStrip1..n, 41.. BottomStrip1..n (n = nStrips from RPCGeom.hh, <= 11), 99 outer box (0 V)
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
import os
# Linear solver, selectable without editing the file:  ELMER_LIN = cg (default) | bicgstab | gmres | direct
# ELMER_TOL = relative residual tolerance (default 1e-9: potentials good to ~1e-9, far below the discretisation error)
# The electrostatic matrix is symmetric positive definite, so CG is the natural choice; ILU2 is more robust than ILU1 for the
# very thin (20 um) high-permittivity graphite layer, whose sliver tets and large permittivity jump make the matrix ill-conditioned.
LIN = os.environ.get('ELMER_LIN', 'cg').lower()
TOL = os.environ.get('ELMER_TOL', '1.0e-9')
# ELMER_PRECOND = ILU2 (default, production) | ILU1 | ILU0. ILU2 stores ~3x the matrix nonzeros and overflows Elmer's
# integer counter on the 5M-node refined meshes ("Number of nonzeros larger than HUGE(Integer)"); ILU0 keeps the
# matrix pattern and always fits. ELMER_MAXIT raises the iteration limit for the weaker preconditioner.
PRECOND = os.environ.get('ELMER_PRECOND', 'ILU2')
MAXIT = os.environ.get('ELMER_MAXIT', '20000')
if LIN == 'direct':
    LS = """  Linear System Solver = Direct
  Linear System Direct Method = %s""" % os.environ.get('ELMER_DIRECT', 'umfpack')   # or mumps (needs less time on big meshes, more memory setup)
else:
    method = {'cg': 'CG', 'bicgstab': 'BiCGStab', 'gmres': 'GCR'}[LIN]
    LS = f"""  Linear System Solver = Iterative
  Linear System Iterative Method = {method}
  Linear System Max Iterations = {MAXIT}
  Linear System Convergence Tolerance = {TOL}
  Linear System Preconditioning = {PRECOND}
  Linear System Residual Output = 100"""
SOLVER = """Equation 1
  Active Solvers(1) = 1
End
Solver 1
  Equation = Electrostatics
  Procedure = "StatElecSolve" "StatElecSolver"
  Variable = Potential
  Variable DOFs = 1
  Calculate Electric Field = False
  Exec Solver = Always
""" + LS + """
  Linear System Abort Not Converged = True
  Steady State Convergence Tolerance = 1.0e-6
End
"""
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
NS = int(P['nStrips'])
labels = [(f'TopStrip{k}', 20 + k) for k in range(1, NS + 1)] + [(f'BottomStrip{k}', 40 + k) for k in range(1, NS + 1)]
for lab, _ in labels:
    t = HEAD.format(mesh='mesh_weight', out=f'weight_{lab}.result') + body_mat(weight_ids) + SOLVER
    for n, (l2, tag) in enumerate(labels, 1):
        t += bc(n, tag, 1.0 if l2 == lab else 0.0)
    t += bc(len(labels) + 1, 99, 0.0)
    write(f'weight_{lab}.sif', t)
dielectrics('dielectrics_weight.dat')
