#!/usr/bin/env python3
"""Setups of the 3D dam break with a box obstacle (Kleefsman et al. 2005, MARIN; SPHERIC benchmark Test 2), see
data/mpsDamBreakObstacle3D.h and README.md. Two meshes from meshes/genTankObstacleHex.py:
  h = 0.03 m  (meshes/dam3d_obs_h30.msh,  125 500 hexes, ~34 GB at N = 4: 4 GPUs)
  h = 0.015 m (meshes/dam3d_obs_h15.msh,  966 357 hexes, ~260 GB: 32 GPUs)
Settings as for the 2D dam break of the paper (h = 1/32): IPDG velocity and pressure, single-pass split, N = 4, property
thickness 6, harmonic density, modal filter 0.05, automatic step at CFL 0.05; plain no-slip walls with the level set wall
slip OUTER at the contact lines; open top (outflow). To t = 6 s; log every 0.05 s, interface every 0.1 s, probes
(probes_kleefsman.txt: P1-P8 pressure, H1-H4 water height) every 1 ms. Outputs relative to solvers/mps:
runs/dam3dobs/<name>/<name> (log, _probes.txt, interface triangles)."""
import os, re
here = os.path.dirname(os.path.abspath(__file__))
M = os.path.dirname(os.path.dirname(here))


def load(f):
    txt = open(f).read()
    return {k: v.strip() for k, v in re.findall(r'^\[([^\]]+)\][^\n]*\n([^\n\[#]*)', txt, re.M)}


base = load(f'{M}/paperSetup/damBreak/setupDamBreakRoundOuterH32Quad2D.rc')
for k in list(base):
    if k.startswith('BOX'):
        base.pop(k)
mu_w = 1.0e-6
base.update({'DATA FILE': 'data/mpsDamBreakObstacle3D.h', 'MESH DIMENSION': '3', 'ELEMENT TYPE': '12',
             'DENSITY INSIDE': '1.0', 'DENSITY OUTSIDE': '0.0012',
             'VISCOSITY INSIDE': f'{mu_w:.6g}', 'VISCOSITY OUTSIDE': f'{mu_w / 55.55:.6g}',
             'GRAVITY X': '0.0', 'GRAVITY Y': '0.0', 'GRAVITY Z': '-9.81', 'SURFACE TENSION': '0.0',
             'LEVEL SET WALL SLIP': 'OUTER', 'CONTACT LINE SLIP WIDTH': '0.0', 'WALL REINITIALIZATION': 'FALSE',
             'WALL BOUNDARY FLAGS': '1',
             'FINAL TIME': '6.0', 'OUTPUT INTERVAL': '0.05', 'OUTPUT TO FILE': 'FALSE',
             'OUTPUT INTERFACE': 'TRUE', 'OUTPUT FILE STRIDE': '2',
             'PROBE FILE': 'paperSetup/damBreakObstacle3D/probes_kleefsman.txt', 'PROBE INTERVAL': '0.001'})
for tag, h, ranks in (('H30', 0.03, 4), ('H15', 0.015, 32)):
    name = f'DamBreakObstacle3D{tag}'
    s = dict(base)
    s.update({'MESH FILE': f'meshes/dam3d_obs_{tag.lower()}.msh',
              'OUTPUT FILE NAME': f'runs/dam3dobs/{name.lower()}/{name.lower()}'})
    with open(f'{here}/setup{name}Hex3D.rc', 'w') as f:
        f.write(f'# 3D dam break with obstacle (Kleefsman et al. 2005, SPHERIC Test 2), h = {h} m, N = 4, to t = 6 s, '
                f'{ranks} GPUs; mesh: python3 meshes/genTankObstacleHex.py meshes/dam3d_obs_{tag.lower()}.msh {h}. '
                f'Written by make_setups.py\n')
        for k, v in s.items():
            f.write(f'[{k}]\n{v}\n\n')
    print('wrote', f'setup{name}Hex3D.rc')
