#!/usr/bin/env python3
"""Setups of the three-dimensional rising bubble benchmark (Adelsberger et al. 2014; Turek, Mierka & Baeumler 2019):
box [0,1]x[0,2]x[0,1], no-slip walls, sphere R=0.25 at (0.5,0.5,0.5), g=0.98; TC1 rho 1000/100, mu 10/1, sigma 24.5,
T=3; TC2 rho 1000/1, mu 10/0.1, sigma 1.96, T=3.5. Numerical settings as for the two-dimensional cases on the same
level of resolution (setupRisingBubbleTC{1,2}H20Quad2D.rc); meshes from meshes/genBoxHex.py (rb3d_h<n>.msh).
The log prints every 0.02 (incl. the sharp 3D measures: volume, area, sphericity, centre of mass, rise velocity);
interface triangles at every output (OUTPUT INTERFACE), no VTU files (1.4 GB per frame on h=1/16)."""
import re, os
here = os.path.dirname(os.path.abspath(__file__))
M = os.path.dirname(os.path.dirname(here))
R = '/home/ali/Desktop/multiphase/results/bubble3d'

def load(f):
    txt = open(f).read()
    return {k: v.strip() for k, v in re.findall(r'^\[([^\]]+)\][^\n]*\n([^\n\[#]*)', txt, re.M)}

cases = {'TC1': (load(f'{M}/paperSetup/risingBubble/setupRisingBubbleTC1H20Quad2D.rc'), '3.0'),
         'TC2': (load(f'{M}/paperSetup/risingBubble/setupRisingBubbleTC2H20Quad2D.rc'), '3.5')}
for tc, (base, T) in cases.items():
    for n in (12, 16):
        s = dict(base)
        name = f'{tc.lower()}_h{n}'
        s.update({'DATA FILE': f'data/mpsRisingBubble3D{tc}.h', 'MESH FILE': f'meshes/rb3d_h{n}.msh',
                  'MESH DIMENSION': '3', 'ELEMENT TYPE': '12', 'FINAL TIME': T,
                  'OUTPUT INTERVAL': '0.02', 'OUTPUT FILE STRIDE': '50', 'OUTPUT INTERFACE': 'TRUE', 'OUTPUT TO FILE': 'FALSE',
                  'OUTPUT FILE NAME': f'{R}/{name}/{name}'})
        if tc == 'TC2':
            # a quarter of the automatic step (explicit variable-viscosity limit): the automatic step fails at t=0.33
            # (h=1/12) and 0.50 (h=1/16), half of it at t=1.00 and 1.17 once the bubble flattens
            s['TIME STEP'] = {12: '4.15e-4', 16: '3.125e-4'}[n]
        for k in ('BOX DIMX', 'BOX DIMY', 'BOX NX', 'BOX NY', 'BOX BOUNDARY FLAG'):
            s.pop(k, None)
        hdr = (f'# 3D rising bubble benchmark {tc}, h=1/{n}, N=4 (Adelsberger et al. 2014; Turek et al. 2019); written by make_setups.py\n'
               f'# run (from solvers/mps): ./mpsMain paperSetup/risingBubble3D/setupRisingBubble3D{tc}H{n}Hex3D.rc > {R}/{name}/{name}.log 2>&1\n')
        with open(f'{here}/setupRisingBubble3D{tc}H{n}Hex3D.rc', 'w') as f:
            f.write(hdr)
            for k, v in s.items():
                f.write(f'[{k}]\n{v}\n\n')
        os.makedirs(f'{R}/{name}', exist_ok=True)
# h=1/32 on Polaris (preemptable queue, one node with 4 A100, one MPI rank per GPU; run from solvers/mps with
# pbs_rb3d.sh). Output relative to solvers/mps in runs/bubble3d/<name>/. TC1: automatic step. TC2: explicit viscosity
# with the step scaled from h=1/16 (3.125e-4) by h^2 (viscous limit, sec:dtformula). *Test: the same to t=0.1 for timing.
R32 = 'runs/bubble3d'
for n, tc in ((32, 'TC1'), (32, 'TC2')):
    base, T = cases[tc]
    for test in (False, True):
        s = dict(base)
        name = f'{tc.lower()}_h{n}' + ('_test' if test else '')
        s.update({'DATA FILE': f'data/mpsRisingBubble3D{tc}.h', 'MESH FILE': f'meshes/rb3d_h{n}.msh',
                  'MESH DIMENSION': '3', 'ELEMENT TYPE': '12', 'FINAL TIME': '0.1' if test else T,
                  'OUTPUT INTERVAL': '0.02', 'OUTPUT FILE STRIDE': '50', 'OUTPUT INTERFACE': 'TRUE', 'OUTPUT TO FILE': 'FALSE',
                  'OUTPUT FILE NAME': f'{R32}/{name}/{name}'})
        if tc == 'TC2':
            s['TIME STEP'] = '7.8e-5'
        for k in ('BOX DIMX', 'BOX DIMY', 'BOX NX', 'BOX NY', 'BOX BOUNDARY FLAG'):
            s.pop(k, None)
        fn = f'setupRisingBubble3D{tc}H{n}{"Test" if test else ""}Hex3D.rc'
        hdr = (f'# 3D rising bubble benchmark {tc}{" (explicit viscosity, dt 7.8e-5)" if tc == "TC2" else ""}, h=1/{n}, N=4{", test to t=0.1" if test else ""}; written by make_setups.py\n'
               f'# Polaris (from solvers/mps): qsub -v SETUP=paperSetup/risingBubble3D/{fn} paperSetup/risingBubble3D/pbs_rb3d.sh\n')
        with open(f'{here}/{fn}', 'w') as f:
            f.write(hdr)
            for k, v in s.items():
                f.write(f'[{k}]\n{v}\n\n')
print('ok')
