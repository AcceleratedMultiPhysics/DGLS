#!/usr/bin/env python3
"""Parallel scaling runs of the coupled solver (paper section "Parallel scalability"): the three-dimensional Rayleigh-Taylor
instability of paperSetup/rayleighTaylor3D (domain [0,d]^2 x [0,4d], z vertical, periodic in x and y, no-slip at the bottom
and top, At = 0.5, Re = 3000, N = 4; data/mpsRayleighTaylor3D.h, the parallel hex BOX mesh, BOX RANKS Z 1 so that every rank
owns full vertical columns, i.e. a lateral process grid P = Px x Py).

Timing only: TIMING WARMUP STEPS (20) untimed steps, then TIMING STEPS (100) timed steps, then the run ends (FINAL TIME is
ignored). No field, interface, checkpoint or probe output at all (OUTPUT TO FILE FALSE, OUTPUT INTERFACE FALSE), so the
runs end quickly; the timer (device synchronization + MPI barrier) covers only the level set part and the flow step, so
setup, kernel compilation and I/O are excluded. The solver prints "TIMING ranks ... per_step ..." at the end.

Problem sizes, chosen for the GPU memory of each machine (about 270 KB per element at N = 4, measured; a rank is kept below
MEMFRAC = 60 % of its GPU memory):

  machine  GPU (rank)              per node  memory   strong (one cell, fixed)            weak (one cell per rank, P0 = 1)
  polaris  A100                    4         40 GB    h = 1/32, 1/48, 1/64                h = 1/16, 1/24, 1/28
  aurora   PVC tile (FLAT mode)    12        64 GB    h = 1/32, 1/48, 1/64                h = 1/16, 1/24, 1/32

  one cell at h = 1/n: 4 n^3 elements, 125 nodes each:
    h = 1/16: 16 384 el (2.0e6 nodes, 4.4 GB)      h = 1/24: 55 296 el (6.9e6, 15 GB)    h = 1/28: 87 808 el (1.1e7, 24 GB)
    h = 1/32: 131 072 el (1.6e7, 35 GB)            h = 1/48: 442 368 el (5.5e7, 119 GB)  h = 1/64: 1 048 576 el (1.3e8, 283 GB)

Strong scaling: node counts 1, 2, 4, ... (full nodes); a P is skipped when one rank would exceed the memory limit or when
the process grid leaves fewer than 2 x 2 element columns per rank. P0 = the smallest P of each size.
Weak scaling: a x b cells, (a, b) = Factor2(P), on the P x 1 ... grid Factor2(P): every rank owns exactly one d x d x 4d cell
(the periodic repetition of the reference cell), P = 1, 2, ... GPUs (including partial nodes).

  python3 make_setups.py                       # writes polaris/{strong,weak}, aurora/{strong,weak} and local/
  python3 make_setups.py --machines polaris --steps 100 --warmup 20

Outputs (relative to solvers/mps): runs/scaling/<machine>/<group>/<name>/<name>.log
"""
import os, re, argparse

here = os.path.dirname(os.path.abspath(__file__))
M = os.path.dirname(os.path.dirname(here))           # solvers/mps

MACHINES = {
    #           model     GPUs/node  GB   strong sizes     strong node counts                    weak sizes    weak ranks
    'polaris': ('CUDA',   4,         40,  (32, 48, 64),    (1, 2, 4, 6, 8, 10),                  (16, 24, 28),
                (1, 2, 4, 8, 16, 24, 32, 40)),                # nodes 1-10 (debug-scaling queue)
    'aurora':  ('DPCPP',  12,        64,  (32, 48, 64),    (1, 2, 4, 8, 16, 32, 64, 128),        (16, 24, 32),
                (1, 2, 6, 12, 24, 48, 96, 192, 384, 768, 1536)),
}
KB_PER_ELEMENT = 270.0
# load sweep: elements per GPU from 2k to the memory limit (one cell of h = 1/n per rank, K0 = 4 n^3), at fixed rank counts
# (1 GPU, 1 node, 2 nodes): throughput per GPU against the load per GPU shows where a GPU is fully used and what the
# halo exchanges cost at each load
LOAD_SIZES = (8, 10, 13, 16, 20, 24, 28, 30)
LOAD_RANKS = {'polaris': (1, 4, 8), 'aurora': (1, 12, 24)}


def load(f):
    txt = open(f).read()
    return {k: v.strip() for k, v in re.findall(r'^\[([^\]]+)\][^\n]*\n([^\n\[#]*)', txt, re.M)}


def factor2(n):
    """libParanumal's Factor2: n = nx*ny with nx >= ny close to each other"""
    nx = round(n ** 0.5)
    for k in range(nx, n + 1):
        if n % k == 0:
            a, b = k, n // k
            return (a, b) if a >= b else (b, a)
    return n, 1


ap = argparse.ArgumentParser()
ap.add_argument('--machines', nargs='+', default=list(MACHINES), choices=list(MACHINES))
ap.add_argument('--model', help='THREAD MODEL override (e.g. OpenCL on Aurora instead of DPCPP)')
ap.add_argument('--steps', type=int, default=100, help='TIMING STEPS (timed)')
ap.add_argument('--warmup', type=int, default=20, help='TIMING WARMUP STEPS (untimed)')
ap.add_argument('--memfrac', type=float, default=0.6, help='largest fraction of the GPU memory per rank')
ap.add_argument('--loadmemfrac', type=float, default=0.8, help='the same for the load sweep')
args = ap.parse_args()

base = load(f'{M}/setups/setupRayleighTaylorSainiH25N4Hex3D.rc')
for k in list(base):
    if k.startswith('BOX') or k.startswith('OUTPUT') or k.startswith('CHECKPOINT') or k.startswith('PROBE'):
        base.pop(k)
base.update({'DATA FILE': 'data/mpsRayleighTaylor3D.h', 'MESH FILE': 'BOX', 'MESH DIMENSION': '3', 'ELEMENT TYPE': '12',
             'POLYNOMIAL DEGREE': '4',
             'DENSITY INSIDE': '3.0', 'DENSITY OUTSIDE': '1.0',
             'VISCOSITY INSIDE': '0.001', 'VISCOSITY OUTSIDE': '0.000333333333333333',
             'GRAVITY X': '0.0', 'GRAVITY Y': '0.0', 'GRAVITY Z': '-1.0', 'SURFACE TENSION': '0.0',
             'TIME STEP': '0', 'CFL NUMBER': '0.5',
             'PRESSURE SOLVER': 'SPLIT', 'PRESSURE ITERATIONS': '1',
             'VELOCITY DISCRETIZATION': 'IPDG', 'PRESSURE DISCRETIZATION': 'IPDG',
             'BOX BOUNDARY FLAG': '1', 'BOX PERIODIC': 'XY', 'BOX RANKS Z': '1', 'BOX DIMZ': '4',
             # V-cycle on the algebraic (parAlmond) levels of the pressure multigrid: the K-cycle's inner products and
             # nested cycles on the tiny coarse levels dominated the multi-rank pressure solve (4 ranks, same iterations:
             # 0.147 -> 0.085 s per step, MPS_PROFILE, 2026-12-12); the other runs of the paper keep the K-cycle
             'PRESSURE PARALMOND CYCLE': 'VCYCLE',
             # timing only, no I/O
             'TIMING STEPS': str(args.steps), 'TIMING WARMUP STEPS': str(args.warmup),
             'FINAL TIME': '100', 'OUTPUT INTERVAL': '100', 'OUTPUT TO FILE': 'FALSE', 'OUTPUT INTERFACE': 'FALSE'})


def box(a, b, n):
    return {'BOX DIMX': str(a), 'BOX DIMY': str(b), 'BOX GLOBAL NX': str(n * a), 'BOX GLOBAL NY': str(n * b),
            'BOX GLOBAL NZ': str(4 * n)}


def write(sub, name, upd, comment):
    s = dict(base)
    s.update(upd)
    s['OUTPUT FILE NAME'] = f'runs/scaling/{sub}/{name.lower()}/{name.lower()}'
    os.makedirs(f'{here}/{sub}', exist_ok=True)
    fn = f'{here}/{sub}/setup{name}Hex3D.rc'
    with open(fn, 'w') as f:
        f.write(f'# 3D Rayleigh-Taylor scaling run (z vertical, periodic in x, y), {comment}; written by make_setups.py\n')
        f.write(f'# {args.warmup} untimed + {args.steps} timed steps, no output\n')
        for k, v in s.items():
            f.write(f'[{k}]\n{v}\n\n')
    return fn


table = []
for mach in args.machines:
    model, gpn, gb, ssizes, snodes, wsizes, wranks = MACHINES[mach]
    model = args.model or model
    kmax = args.memfrac * gb * 1e6 / KB_PER_ELEMENT            # largest elements per rank
    for g in ('strong', 'weak', 'load'):                       # fresh lists
        d = f'{here}/{mach}/{g}'
        if os.path.isdir(d):
            for f in os.listdir(d):
                if f.endswith('.rc'): os.remove(os.path.join(d, f))
    for n in ssizes:
        K = 4 * n ** 3
        for nodes in snodes:
            P = nodes * gpn
            a, b = factor2(P)
            if K / P > kmax or n // a < 2 or n // b < 2:
                continue
            write(f'{mach}/strong', f'Strong{mach.capitalize()}H{n}P{P}', {**box(1, 1, n), 'THREAD MODEL': model},
                  f'{mach}, strong scaling, h = 1/{n}, {K} elements, {P} ranks on {nodes} node(s), grid {a} x {b}, '
                  f'{K // P} elements per rank')
            table.append((mach, 'strong', n, P, nodes, K, K // P))
    for n in wsizes:
        K0 = 4 * n ** 3
        if K0 > kmax:
            print(f'skip weak h=1/{n} on {mach}: {K0} elements per rank exceed the memory limit'); continue
        for P in wranks:
            a, b = factor2(P)
            write(f'{mach}/weak', f'Weak{mach.capitalize()}H{n}P{P}', {**box(a, b, n), 'THREAD MODEL': model},
                  f'{mach}, weak scaling, h = 1/{n}, {a} x {b} cells, {K0 * P} elements, {P} ranks '
                  f'({K0} elements = one cell per rank)')
            table.append((mach, 'weak', n, P, -(-P // gpn), K0 * P, K0))

    kload = args.loadmemfrac * gb * 1e6 / KB_PER_ELEMENT
    for n in LOAD_SIZES:
        K0 = 4 * n ** 3
        if K0 > kload:
            print(f'skip load h=1/{n} on {mach}: {K0} elements per rank exceed the memory limit'); continue
        for P in LOAD_RANKS[mach]:
            a, b = factor2(P)
            write(f'{mach}/load', f'Load{mach.capitalize()}H{n}P{P}', {**box(a, b, n), 'THREAD MODEL': model},
                  f'{mach}, load sweep, h = 1/{n}, {a} x {b} cells, {K0 * P} elements, {P} ranks '
                  f'({K0} elements = one cell per rank)')
            table.append((mach, 'load', n, P, -(-P // gpn), K0 * P, K0))

# local check (laptop): a two-rank weak run at h = 1/8 (2 cells) and a one-rank strong run, a few steps
write('local', 'LocalWeakH8P2', {**box(2, 1, 8), 'THREAD MODEL': 'CUDA', 'TIMING STEPS': '10', 'TIMING WARMUP STEPS': '5'},
      'local check, weak layout, 2 cells of h = 1/8 on 2 ranks')
write('local', 'LocalStrongH8P1', {**box(1, 1, 8), 'THREAD MODEL': 'CUDA', 'TIMING STEPS': '10', 'TIMING WARMUP STEPS': '5'},
      'local check, one cell of h = 1/8 on 1 rank')

with open(f'{here}/runs_table.txt', 'w') as f:
    f.write('# machine group h P nodes elements elements_per_rank GB_per_rank\n')
    for r in table:
        f.write(f'{r[0]:8s} {r[1]:6s} 1/{r[2]:<3d} {r[3]:5d} {r[4]:4d} {r[5]:10d} {r[6]:8d} {r[6] * KB_PER_ELEMENT / 1e6:6.1f}\n')
print(f'{len(table)} setups; list in {here}/runs_table.txt')
