#!/usr/bin/env python3
"""Hex3D vs Quad2D parity runs: extruded Rayleigh-Taylor (MODE 0, h=1/10, N=4, two hexes in z) against the 2D RT
on the same quad mesh, for the options that used to be Quad2D only (ADVECTION SUBCYCLES, VISCOUS TREATMENT IMPLICIT).
Writes <case>_{2d,3d}.rc here; base settings from setups/setupRayleighTaylorCheckHex3D.rc."""
import re, os
M = '/home/ali/Desktop/multiphase/libparanumal/solvers/mps'
here = os.path.dirname(os.path.abspath(__file__))
OUT = '/home/ali/Desktop/multiphase/results/hex_parity'   # run outputs
txt = open(M + '/setups/setupRayleighTaylorCheckHex3D.rc').read()
base = {}
for k, v in re.findall(r'^\[([^\]]+)\][^\n]*\n([^\n\[#]*)', txt, re.M):
    base[k] = v.strip()
common = {'FINAL TIME': '1.0', 'OUTPUT INTERVAL': '0.25', 'OUTPUT TO FILE': 'TRUE',
          'DIVERGENCE PENALTY FACTOR': '0', 'CONTINUITY PENALTY FACTOR': '0', 'TIME STEP': '0.01',
          'LEVEL SET CUBATURE': '0', 'ADVECTION TYPE': 'COLLOCATION'}   # the earlier checks: collocation (no longer the default)
cases = {
  'sub2':     {'ADVECTION SUBCYCLES': '2'},
  'impl':     {'VISCOUS TREATMENT': 'IMPLICIT', 'VISCOSITY INSIDE': '0.01'},
  'implc0':   {'VISCOUS TREATMENT': 'IMPLICIT', 'VISCOSITY INSIDE': '0.01', 'VELOCITY DISCRETIZATION': 'CONTINUOUS',
               'PRESSURE DISCRETIZATION': 'CONTINUOUS'},
  'explref':  {'VISCOSITY INSIDE': '0.01'},
  'lscub':    {'VISCOSITY INSIDE': '0.01', 'LEVEL SET CUBATURE': '-1', 'ADVECTION TYPE': 'CUBATURE'},
}
for name, opt in cases.items():
    for dim in (2, 3):
        s = dict(base); s.update(common); s.update(opt)
        if dim == 2:
            s.update({'DATA FILE': 'data/mpsRayleighTaylorSaini2D.h', 'MESH FILE': 'meshes/rt2d_h10.msh',
                      'MESH DIMENSION': '2', 'ELEMENT TYPE': '4'})
        else:
            s.update({'MESH FILE': 'meshes/rt3d_h10.msh',
                      'VELOCITY IPDG PENALTY FACTOR': '0.428571428571429',
                      'PRESSURE IPDG PENALTY FACTOR': '0.428571428571429'})
        s['OUTPUT FILE NAME'] = f'{OUT}/{name}_{dim}d'
        with open(f'{here}/{name}_{dim}d.rc', 'w') as f:
            for k, v in s.items():
                f.write(f'[{k}]\n{v}\n\n')
print('ok')

# x<->z mirror pairs on the full box [0,1]x[0,4]x[0,1], h=1/8 (w carries the flow in MODE 1)
mirror = {'msub2': {'ADVECTION SUBCYCLES': '2'},
          'mimpl': {'VISCOUS TREATMENT': 'IMPLICIT', 'VISCOSITY INSIDE': '0.01'}}
for name, opt in mirror.items():
    for mode in (0, 1):
        s = dict(base); s.update(common); s.update(opt)
        s.update({'MESH FILE': 'meshes/rt3dfull_h8.msh', 'DATA FILE': f'data/mpsRayleighTaylorSaini3DMode{mode}.h',
                  'FINAL TIME': '0.5', 'OUTPUT INTERVAL': '0.125',
                  'VELOCITY IPDG PENALTY FACTOR': '0.428571428571429',
                  'PRESSURE IPDG PENALTY FACTOR': '0.428571428571429'})
        s['OUTPUT FILE NAME'] = f'{OUT}/{name}_m{mode}'
        with open(f'{here}/{name}_m{mode}.rc', 'w') as f:
            for k, v in s.items():
                f.write(f'[{k}]\n{v}\n\n')
print('mirror ok')
