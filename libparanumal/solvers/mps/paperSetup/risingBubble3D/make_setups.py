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
# h=1/32 and 1/64 on Polaris (preemptable queue, one MPI rank per A100: h=1/32 on 1 node / 4 ranks, 16384 elements per
# GPU; h=1/64 on 2 nodes / 8 ranks, 65536 elements per GPU). Submit with submit_polaris.sh (pbs_rb3d.sh). Output relative to solvers/mps
# in runs/bubble3d/<name>/. TC1: automatic step. TC2: explicit viscosity, the step of h=1/16 (3.125e-4) scaled by h^2
# (viscous limit, sec:dtformula). TC2Impl (h=1/64 only, alternative): implicit viscosity at the automatic step (about 16x
# fewer steps, ~2.5x the cost per step). Checkpoints every 0.1 (preemptable jobs continue from the last one with the
# same number of ranks). *Test: the same to t=0.1 with a checkpoint at 0.05, for timing and to try a continuation.
R32 = 'runs/bubble3d'
CHK = {False: '0.1', True: '0.05'}
for n in (32, 64):
    for tc in ('TC1', 'TC2', 'TC2Impl'):
        if tc == 'TC2Impl' and n != 64:
            continue
        base, T = cases[tc[:3]]
        for test in (False, True):
            s = dict(base)
            name = f'{tc.lower()}_h{n}' + ('_test' if test else '')
            s.update({'DATA FILE': f'data/mpsRisingBubble3D{tc[:3]}.h', 'MESH FILE': f'meshes/rb3d_h{n}.msh',
                      'MESH DIMENSION': '3', 'ELEMENT TYPE': '12', 'FINAL TIME': '0.1' if test else T,
                      'OUTPUT INTERVAL': '0.02', 'OUTPUT FILE STRIDE': '50', 'OUTPUT INTERFACE': 'TRUE', 'OUTPUT TO FILE': 'FALSE',
                      'OUTPUT FILE NAME': f'{R32}/{name}/{name}', 'CHECKPOINT INTERVAL': CHK[test]})
            if tc == 'TC2':
                s['TIME STEP'] = {32: '7.8e-5', 64: '1.95e-5'}[n]
            if tc == 'TC2Impl':
                s.update({'TIME STEP': '0', 'VISCOUS TREATMENT': 'IMPLICIT', 'IMPLICIT VISCOUS TOLERANCE': '1e-6',
                          'IMPLICIT VISCOUS MAX ITERATIONS': '40'})
            for k in ('BOX DIMX', 'BOX DIMY', 'BOX NX', 'BOX NY', 'BOX BOUNDARY FLAG'):
                s.pop(k, None)
            fn = f'setupRisingBubble3D{tc}H{n}{"Test" if test else ""}Hex3D.rc'
            visc = {'TC1': '', 'TC2': f' (explicit viscosity, dt {s.get("TIME STEP")})', 'TC2Impl': ' (implicit viscosity, auto dt)'}[tc]
            hdr = (f'# 3D rising bubble benchmark {tc[:3]}{visc}, h=1/{n}, N=4{", test to t=0.1" if test else ""}; written by make_setups.py\n'
                   f'# Polaris (from solvers/mps): paperSetup/risingBubble3D/submit_polaris.sh {tc} H{n}{" test" if test else ""}\n')
            with open(f'{here}/{fn}', 'w') as f:
                f.write(hdr)
                for k, v in s.items():
                    f.write(f'[{k}]\n{v}\n\n')
print('ok')
