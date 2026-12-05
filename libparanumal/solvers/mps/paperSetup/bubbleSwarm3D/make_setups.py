#!/usr/bin/env python3
"""Gravity-driven bubble swarms in a fully periodic cube [-L/2, L/2]^3 (libParanumal hex BOX, BOX PERIODIC XYZ, no
boundaries). The bubbles are spheres of diameter D = 1 at random, non-overlapping positions (minimum centre distance
DMIN*D with periodic images; fixed seed), at rest at t = 0, with the fluid properties of the 3D rising bubble benchmark
TC1 made dimensionless with D, g and the liquid: rho_l = 1, rho_g = 0.1, Re = rho_l sqrt(g D) D / mu_l = 35
(mu_l = 1/35, mu_g = mu_l/10), Eo = rho_l g D^2 / sigma = 10 (sigma = 0.1), g = 1 in -z, time unit sqrt(D/g).
In a fully periodic domain the pressure cannot carry the hydrostatic gradient, so the weight of the mean density is
removed (GRAVITY MEAN DENSITY TRUE: body force g (1 - <rho>/rho)); the swarm then rises through liquid that sinks
slightly, with zero net momentum. The log has a "swarm" line at every output: void fraction, mean vertical velocity of
the gas, of the liquid and of the mixture, slip w_gas - w_liquid, mean density, momentum.

For every configuration a data header data/mpsBubbleSwarm3D_N<n>L<L>.h is written (bubble centres, periodic
minimum-image distance), and a setup:

  setupBubbleSwarmN<n>L<L>H<1/h>Hex3D.rc     n bubbles in the cube of side L*D, h = D/<1/h>, N = 4
                                             outputs runs/swarm3d/<name>/<name> (log every 0.05, interface every 0.5)

  name          bubbles  L   alpha  1/h  elements   memory   GPUs (40 GB)
  N1L2H8          1      2   6.5%    8      4 096    1.1 GB   1     single bubble per cell = ordered array (reference)
  N8L4H8          8      4   6.5%    8     32 768    8.8 GB   1
  N64L8H8        64      8   6.5%    8    262 144     70 GB   4
  N64L8H16       64      8   6.5%   16  2 097 152    565 GB  32     resolution check of N64L8H8
  N512L16H8     512     16   6.5%    8  2 097 152    565 GB  32     large swarm
  local: N8L4H4 (4 096 elements, laptop check to t = 3)

usage: python3 make_setups.py [--T 30] [--model CUDA] [--seed 1]
"""
import os, re, math, random, argparse
here = os.path.dirname(os.path.abspath(__file__))
M = os.path.dirname(os.path.dirname(here))

ap = argparse.ArgumentParser()
ap.add_argument('--T', type=float, default=30.0, help='final time (units sqrt(D/g))')
ap.add_argument('--model', default='CUDA', choices=['CUDA', 'HIP', 'OpenCL'])
ap.add_argument('--seed', type=int, default=1)
args = ap.parse_args()

D, R = 1.0, 0.5
DMIN = 1.5            # minimum centre distance / D (gap of half a diameter)


def load(f):
    txt = open(f).read()
    return {k: v.strip() for k, v in re.findall(r'^\[([^\]]+)\][^\n]*\n([^\n\[#]*)', txt, re.M)}


def place(n, L, seed):
    """random sequential addition in the periodic cube [-L/2, L/2)^3; a single bubble sits at the centre"""
    if n == 1:
        return [(0.0, 0.0, 0.0)]
    rng = random.Random(seed)
    pts = []
    tries = 0
    while len(pts) < n:
        tries += 1
        if tries > 2000000:
            raise RuntimeError(f'cannot place {n} bubbles in L={L}')
        p = tuple(rng.uniform(-L / 2, L / 2) for _ in range(3))
        ok = True
        for q in pts:
            d2 = 0.0
            for a, b in zip(p, q):
                d = a - b
                d -= L * round(d / L)
                d2 += d * d
            if d2 < (DMIN * D) ** 2:
                ok = False
                break
        if ok:
            pts.append(p)
    return pts


def header(n, L, pts):
    fn = f'data/mpsBubbleSwarm3D_N{n}L{L}.h'
    alpha = n * math.pi * D ** 3 / 6 / L ** 3
    lines = [f'''/* Bubble swarm in the fully periodic cube [-{L/2:g},{L/2:g}]^3 (BOX PERIODIC XYZ): {n} spheres of radius {R:g}
   (void fraction {alpha:.4f}), centres from paperSetup/bubbleSwarm3D/make_setups.py (seed {args.seed}, minimum centre
   distance {DMIN:g} D with periodic images). phi < 0 inside the bubbles. Fluid at rest, p = 0 (the weight of the mean
   density is removed by GRAVITY MEAN DENSITY, so there is no hydrostatic pressure to start from). */
#define MPS_SWARM_L {L:.1f}
#define MPS_SWARM_R {R:.6f}

// distance to the centre (cx,cy,cz), minimum image in the periodic cube
dfloat mpsSwarmDist(const dfloat x, const dfloat y, const dfloat z,
                    const dfloat cx, const dfloat cy, const dfloat cz){{
  dfloat dx = x - cx, dy = y - cy, dz = z - cz;
  dx -= MPS_SWARM_L*round(dx/MPS_SWARM_L);
  dy -= MPS_SWARM_L*round(dy/MPS_SWARM_L);
  dz -= MPS_SWARM_L*round(dz/MPS_SWARM_L);
  return sqrt(dx*dx + dy*dy + dz*dz);
}}

// signed distance to the union of the bubbles
dfloat mpsSwarmPhi(const dfloat x, const dfloat y, const dfloat z){{
  dfloat d = 1.0e30;''']
    for (cx, cy, cz) in pts:
        lines.append(f'  d = fmin(d, mpsSwarmDist(x, y, z, {cx:.8f}, {cy:.8f}, {cz:.8f}));')
    lines.append('  return d - MPS_SWARM_R;\n}\n')
    lines.append(r'''// ---- flow (ins) macros: no boundaries (fully periodic); the boundary macros are never used ----
#define insInitialConditions3D(nu, t, x, y, z, u, v, w, p) \
{                                                         \
  *(u) = 0.0; *(v) = 0.0; *(w) = 0.0; *(p) = 0.0;         \
}

#define insVelocityDirichletConditions3D(bc, nu, t, x, y, z, nx, ny, nz, uM, vM, wM, uB, vB, wB) \
{ *(uB) = 0.f; *(vB) = 0.f; *(wB) = 0.f; }

#define insVelocityNeumannConditions3D(bc, nu, t, x, y, z, nx, ny, nz, uxM, uyM, uzM, vxM, vyM, vzM, wxM, wyM, wzM, uxB, uyB, uzB, vxB, vyB, vzB, wxB, wyB, wzB) \
{ *(uxB) = uxM; *(uyB) = uyM; *(uzB) = uzM; *(vxB) = vxM; *(vyB) = vyM; *(vzB) = vzM; *(wxB) = wxM; *(wyB) = wyM; *(wzB) = wzM; }

#define insPressureDirichletConditions3D(bc, nu, t, x, y, z, nx, ny, nz, pM, pB) \
{ *(pB) = pM; }

#define insPressureNeumannConditions3D(bc, nu, t, x, y, z, nx, ny, nz, pxM, pyM, pzM, pxB, pyB, pzB) \
{ *(pxB) = 0.f; *(pyB) = 0.f; *(pzB) = 0.f; }

// ---- level set macros ----
#define mpsPrescribedVelocity3D(t, x, y, z, u, v, w) \
{ *(u) = 0.0; *(v) = 0.0; *(w) = 0.0; }

#define mpsExactLevelSet3D(t, x, y, z, phi) \
{ *(phi) = mpsSwarmPhi(x, y, z); }

#define mpsLevelSetDirichletConditions3D(bc, t, x, y, z, nx, ny, nz, phiM, phiB) \
{ *(phiB) = phiM; }
''')
    with open(f'{M}/{fn}', 'w') as f:
        f.write('\n'.join(lines))
    return fn, alpha


base = load(f'{M}/paperSetup/risingBubble/setupRisingBubbleTC1H20Quad2D.rc')
for k in list(base):
    if k.startswith('BOX'):
        base.pop(k)
mu_l = 1.0 / 35.0
base.update({'MESH FILE': 'BOX', 'MESH DIMENSION': '3', 'ELEMENT TYPE': '12', 'POLYNOMIAL DEGREE': '4',
             'THREAD MODEL': args.model,
             'DENSITY INSIDE': '0.1', 'DENSITY OUTSIDE': '1.0',
             'VISCOSITY INSIDE': f'{mu_l / 10:.10g}', 'VISCOSITY OUTSIDE': f'{mu_l:.10g}',
             'SURFACE TENSION': '0.1',
             'GRAVITY X': '0.0', 'GRAVITY Y': '0.0', 'GRAVITY Z': '-1.0', 'GRAVITY MEAN DENSITY': 'TRUE',
             'BOX PERIODIC': 'XYZ', 'BOX BOUNDARY FLAG': '1', 'BOX RANKS Z': '0',
             'TIME STEP': '0', 'CFL NUMBER': '0.5',
             'PRESSURE SOLVER': 'SPLIT', 'PRESSURE ITERATIONS': '1',
             'VELOCITY DISCRETIZATION': 'IPDG', 'PRESSURE DISCRETIZATION': 'IPDG',
             'OUTPUT TO FILE': 'FALSE', 'OUTPUT INTERFACE': 'TRUE', 'OUTPUT INTERVAL': '0.05', 'OUTPUT FILE STRIDE': '10'})

configs = [  # (bubbles, L, 1/h, final time, comment)
    (1, 2, 8, args.T, 'single bubble per periodic cell (ordered array), reference'),
    (8, 4, 8, args.T, '1 GPU'),
    (64, 8, 8, args.T, '4 GPUs'),
    (64, 8, 16, args.T, '32 GPUs, resolution check'),
    (512, 16, 8, args.T, '32 GPUs, large swarm'),
    (8, 4, 4, 3.0, 'laptop check'),
]
hdrs = {}
for n, L, hi, T, com in configs:
    if (n, L) not in hdrs:
        hdrs[(n, L)] = header(n, L, place(n, L, args.seed))
    fn, alpha = hdrs[(n, L)]
    local = (hi == 4)
    name = f'BubbleSwarm{"Local" if local else ""}N{n}L{L}H{hi}'
    K = (L * hi) ** 3
    s = dict(base)
    s.update({'DATA FILE': fn, 'FINAL TIME': f'{T:g}',
              'BOX DIMX': str(L), 'BOX DIMY': str(L), 'BOX DIMZ': str(L),
              'BOX GLOBAL NX': str(L * hi), 'BOX GLOBAL NY': str(L * hi), 'BOX GLOBAL NZ': str(L * hi),
              'OUTPUT FILE NAME': f'runs/swarm3d/{name.lower()}/{name.lower()}'})
    with open(f'{here}/setup{name}Hex3D.rc', 'w') as f:
        f.write(f'# Bubble swarm, {n} bubbles (D = 1) in the periodic cube of side {L}, void fraction {alpha:.4f}, '
                f'h = 1/{hi}, N = 4, {K} elements ({K * 270e3 / 1e9:.1f} GB), to t = {T:g}; {com}. Written by make_setups.py\n')
        for k, v in s.items():
            f.write(f'[{k}]\n{v}\n\n')
    print(f'{name:28s} alpha {alpha:.4f}  elements {K:9d}  {K * 270e3 / 1e9:6.1f} GB')
