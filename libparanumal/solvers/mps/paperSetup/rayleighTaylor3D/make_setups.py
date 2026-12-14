#!/usr/bin/env python3
"""Setups of the three-dimensional Rayleigh-Taylor instability with the vertical axis z (paper: domain [0,d]^2 x [0,4d],
periodic in x and y, no-slip at the bottom and top, At = 0.5, Re = sqrt(g d^3)/nu = 3000 with nu_l = nu_g, interface
eta = 2d + 0.05 d (cos 2 pi x/d + cos 2 pi y/d)); data/mpsRayleighTaylor3D.h, the libParanumal hex BOX mesh (built in
parallel by every rank, no mesh file), BOX RANKS Z 1 so that every rank owns full columns (equal interface work).
Settings as for the two-dimensional RT case: IPDG velocity and pressure, single-pass split, N = 4.

Three mesh sizes, h = 1/16, 1/32, 1/64 (n = 1/h elements per d):

  [TAG/]contour/  setupRT3DContourH{16,32,64}Hex3D.rc      one cell, to t = 4, log and zero-level triangles every 0.1
                                                             (16 384 / 131 072 / 1 048 576 elements; 1 / 4 / 16 GPUs)
  [TAG/]strong/   setupRT3DStrongH{n}P{P}Hex3D.rc          one cell at h = 1/n, fixed, on P ranks
                                                             (P >= 1, 2, 16 for n = 16, 32, 64 on 40 GB GPUs)
  [TAG/]weak/     setupRT3DWeakH{n}P{P}Hex3D.rc            every rank owns a column of 16 x 16 x 4n elements (a whole
                                                             d x d x 4d cell for n = 16, a quarter of one for n = 32, a
                                                             sixteenth for n = 64: K0 = 16 384, 32 768, 65 536 elements per
                                                             rank); the domain is a x b cells, (a, b) = Factor2(P n^2/256),
                                                             so P is a multiple of 1, 4, 16
  local/          small checks on a workstation (periodic box against slip side walls, rank counts, timer, weak layout)

GPU memory is about 2.15 KB per node (N = 4: 125 nodes, i.e. about 270 KB per element; measured on the laptop):
4.4 GB for the h = 1/16 cell, 35 GB for h = 1/32 and 280 GB for h = 1/64; 4.4 / 8.8 / 17.6 GB per rank in the weak runs.
Scaling runs: TIMING WARMUP STEPS 20 untimed steps, then TIMING STEPS 100 timed steps; the solver prints a "TIMING"
line (wall time per step after device synchronization and a barrier; setup, kernel compilation and output excluded).
Output names are relative to solvers/mps: runs/rt3d/[TAG/]<group>/<name>/<name>.

  python3 make_setups.py                                   # CUDA (Polaris, MareNostrum 5), default rank lists
  python3 make_setups.py --tag aurora --model OpenCL --weak 1 3 12 48 192 768 --strong 1 2 3 6 12 24 48 96 192 384 768
"""
import os, re, argparse
here = os.path.dirname(os.path.abspath(__file__))
M = os.path.dirname(os.path.dirname(here))


def load(f):
    txt = open(f).read()
    return {k: v.strip() for k, v in re.findall(r'^\[([^\]]+)\][^\n]*\n([^\n\[#]*)', txt, re.M)}


def factor2(n):
    """libParanumal's Factor2: n = nx*ny with nx >= ny close to each other"""
    nx = round(n ** 0.5)
    for k in range(nx, n):
        if n % k == 0:
            a, b = k, n // k
            return (a, b) if a >= b else (b, a)
    return n, 1


ap = argparse.ArgumentParser()
ap.add_argument('--tag', default='', help='subdirectory for the setups and the outputs (e.g. aurora)')
ap.add_argument('--model', default='CUDA', choices=['CUDA', 'HIP', 'OpenCL'], help='THREAD MODEL')
ap.add_argument('--weak', type=int, nargs='+', default=[1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024],
                help='weak scaling ranks (for h = 1/32 and 1/64 only the multiples of 4 and 16 are used)')
ap.add_argument('--strong', type=int, nargs='+', default=[1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024],
                help='strong scaling ranks (limited per size by the memory and by at least 2 x 2 x 4n elements per rank)')
ap.add_argument('--steps', type=int, default=100, help='TIMING STEPS')
ap.add_argument('--warmup', type=int, default=20, help='TIMING WARMUP STEPS')
args = ap.parse_args()
TAG = args.tag.strip('/')

base = load(f'{M}/setups/setupRayleighTaylorSainiH25N4Hex3D.rc')
for k in list(base):
    if k.startswith('BOX'):
        base.pop(k)
base.update({'DATA FILE': 'data/mpsRayleighTaylor3D.h', 'MESH FILE': 'BOX', 'MESH DIMENSION': '3', 'ELEMENT TYPE': '12',
             'POLYNOMIAL DEGREE': '4', 'THREAD MODEL': args.model,
             'DENSITY INSIDE': '3.0', 'DENSITY OUTSIDE': '1.0',
             'VISCOSITY INSIDE': '0.001', 'VISCOSITY OUTSIDE': '0.000333333333333333',
             'GRAVITY X': '0.0', 'GRAVITY Y': '0.0', 'GRAVITY Z': '-1.0', 'SURFACE TENSION': '0.0',
             'TIME STEP': '0', 'CFL NUMBER': '0.5',
             'PRESSURE SOLVER': 'SPLIT', 'PRESSURE ITERATIONS': '1',
             'VELOCITY DISCRETIZATION': 'IPDG', 'PRESSURE DISCRETIZATION': 'IPDG',
             'BOX BOUNDARY FLAG': '1', 'BOX PERIODIC': 'XY', 'BOX RANKS Z': '1', 'BOX DIMZ': '4',
             'OUTPUT TO FILE': 'FALSE', 'OUTPUT INTERFACE': 'TRUE', 'OUTPUT FILE STRIDE': '1'})


def write(group, name, upd, comment):
    s = dict(base)
    s.update(upd)
    g = f'{TAG}/{group}' if (TAG and group != 'local') else group
    s['OUTPUT FILE NAME'] = f'runs/rt3d/{g}/{name.lower()}/{name.lower()}'
    os.makedirs(f'{here}/{g}', exist_ok=True)
    fn = f'{here}/{g}/setup{name}Hex3D.rc'
    with open(fn, 'w') as f:
        f.write(f'# 3D Rayleigh-Taylor (z vertical, periodic in x, y), {comment}; written by make_setups.py\n')
        for k, v in s.items():
            f.write(f'[{k}]\n{v}\n\n')
    return fn


def box(a, b, n):
    return {'BOX DIMX': str(a), 'BOX DIMY': str(b), 'BOX GLOBAL NX': str(n * a), 'BOX GLOBAL NY': str(n * b),
            'BOX GLOBAL NZ': str(4 * n)}


timing = {'TIMING STEPS': str(args.steps), 'TIMING WARMUP STEPS': str(args.warmup), 'OUTPUT INTERFACE': 'FALSE',
          'FINAL TIME': '100', 'OUTPUT INTERVAL': '100'}
# contour runs (one cell)
for n in (16, 32, 64):
    write('contour', f'RT3DContourH{n}', {**box(1, 1, n), 'FINAL TIME': '4.0', 'OUTPUT INTERVAL': '0.1'},
          f'h = 1/{n}, {4 * n ** 3} elements, to t = 4')
# h = 1/32 at N = 3 (64 nodes per element instead of 125: about 18 GB instead of 35 GB)
write('contour', 'RT3DContourH32N3', {**box(1, 1, 32), 'POLYNOMIAL DEGREE': '3', 'FINAL TIME': '4.0',
      'OUTPUT INTERVAL': '0.1'}, 'h = 1/32, N = 3, 131072 elements, to t = 4')
# strong scaling: one cell at h = 1/n; smallest P by the memory (40 GB), largest with 2 x 2 element columns per rank
PMIN = {16: 1, 32: 2, 64: 16}
for n in (16, 32, 64):
    for P in args.strong:
        a, b = factor2(P)
        if P < PMIN[n] or n // a < 2 or n // b < 2:
            continue
        write('strong', f'RT3DStrongH{n}P{P}', {**box(1, 1, n), **timing},
              f'strong scaling, h = 1/{n}, {4 * n ** 3} elements, run with {P} ranks ({a} x {b}, '
              f'{4 * n ** 3 // P} elements per rank)')
# weak scaling: every rank owns a column of 16 x 16 x 4n elements; the domain is a x b cells of d x d x 4d
M16 = 16
for n in (16, 32, 64):
    r = (n // M16) ** 2                       # ranks per cell
    for P in args.weak:
        if P % r:
            continue
        a, b = factor2(P // r)
        px, py = factor2(P)                   # rank grid of the BOX mesh (BOX RANKS Z 1)
        if (n * a) % px or (n * b) % py or (n * a) // px != M16 or (n * b) // py != M16:
            print(f'skip weak h=1/{n} P={P}: rank grid {px} x {py} does not give 16 x 16 columns on {a} x {b} cells')
            continue
        write('weak', f'RT3DWeakH{n}P{P}', {**box(a, b, n), **timing},
              f'weak scaling, h = 1/{n}, {a} x {b} cells, {4 * n ** 3 * a * b} elements, run with {P} ranks '
              f'({M16 * M16 * 4 * n} elements per rank)')
# local checks: periodic box against the same cell with slip side walls (genBoxHex mesh), rank counts, timer
write('local', 'RT3DLocalPerH8', {**box(1, 1, 8), 'FINAL TIME': '0.6', 'OUTPUT INTERVAL': '0.1'},
      'local check, periodic, h = 1/8')
write('local', 'RT3DLocalSlipH8', {'MESH FILE': 'meshes/rt3dz_h8.msh', 'FINAL TIME': '0.6', 'OUTPUT INTERVAL': '0.1'},
      'local check, slip side walls (meshes/rt3dz_h8.msh), h = 1/8')
write('local', 'RT3DLocalContourH8', {**box(1, 1, 8), 'FINAL TIME': '3.0', 'OUTPUT INTERVAL': '0.1'},
      'local contour check, h = 1/8, to t = 3')
write('local', 'RT3DLocalContourH12', {**box(1, 1, 12), 'FINAL TIME': '4.0', 'OUTPUT INTERVAL': '0.1'},
      'local contour run, h = 1/12 (6912 elements, fits a 4 GB GPU), to t = 4')
write('local', 'RT3DLocalTimingH12', {**box(1, 1, 12), **timing}, 'local timer check, h = 1/12')
write('local', 'RT3DLocalWeakH6P4', {**box(2, 2, 6), **timing}, 'local weak check, 2 x 2 cells of h = 1/6, 4 ranks')
write('local', 'RT3DLocalWeakSubH8P4', {**box(1, 1, 8), **timing, 'TIMING STEPS': '10', 'TIMING WARMUP STEPS': '5'},
      'local check of the sub-cell weak layout: one cell of h = 1/8 on 4 ranks (4 x 4 x 32 columns)')
print('ok')
