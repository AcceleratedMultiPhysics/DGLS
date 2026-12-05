#!/usr/bin/env python3
"""Turbulent bubbly upflow in a vertical channel, Lu & Tryggvason (2013, J. Fluid Mech. 732, 166-189), table 1:
domain pi x 2 x pi/2 (streamwise x, wall-normal y, spanwise z; half-width h = 1), periodic in x and z, no-slip walls at
y = -1, 1 (libParanumal hex BOX, centred at the origin: x in [-pi/2, pi/2], z in [-pi/4, pi/4]); rho_l = 1, rho_b = 0.1,
mu_l = mu_b = 1/6000, sigma = 0.00512, g = 0.1 in -x (upflow in +x); Re+ = 250 from the total pressure gradient
beta = -rho_l nu_l^2 Re+^2 / h^3 = -0.001736 (eq. 2.4), applied as the uniform force -beta in +x (DRIVING FORCE X) with
the weight of the mean mixture removed (GRAVITY MEAN DENSITY), i.e. their eq. (2.1). Bubbles: 140 of diameter 0.16
(void fraction 0.0304, Eo = 0.5, Mo = 5.75e-10), or 119 small and one large of diameter 0.44 (Eo = 3.78).
Expected steady state (their eqs. 3.1-3.2): core void fraction 0.0107, wall layers (one diameter thick) 0.1317;
single-phase bulk velocity 0.674 (Re = 8088 on the channel width).

Procedure, as in the paper: a single-phase turbulent flow at the same beta first, then the bubbles are placed into it.
  1. setupBubblyChannelSpinup<M>Hex3D.rc   no bubbles; initial condition: Reichardt mean profile (u_tau = sqrt(-beta h)
                                            = 0.0417) plus divergence-free perturbations (streamwise vortices and
                                            spanwise-modulated streaks, 10 % of the bulk velocity); to t = T_SPINUP,
                                            checkpoints every 50 time units
  2. setupBubblyChannelN140<M>Hex3D.rc     restart from the spin-up checkpoint, RESTART LEVEL SET INITIAL (bubbles placed
     setupBubblyChannelN119L1<M>Hex3D.rc   at random, non-overlapping, at least 0.25 d from the walls); to + T_BUBBLY
Meshes (N = 4): M = H40: 80 x 50 x 40 elements (h ~ 0.039 = 10 wall units, 160 000 elements, ~43 GB, 8 GPUs);
                M = H24: 128 x 82 x 64 (h ~ 0.0245 = 6 wall units, node spacing ~1.5 wall units as their grid,
                672 000 elements, ~180 GB, 32 GPUs). Run steps 1 and 2 on the same mesh and the same number of ranks.
Outputs (relative to solvers/mps): runs/channel3d/<name>/<name>: log every time unit (with the swarm line: void
fraction, gas and liquid mean velocity), wall-normal profiles <name>_profiles.txt every time unit (PROFILE AXIS Y, 100
bins), interface triangles every 10 time units, checkpoints <name>_chk_<rank>.chk.
"""
import os, re, math, random, argparse
here = os.path.dirname(os.path.abspath(__file__))
M = os.path.dirname(os.path.dirname(here))

ap = argparse.ArgumentParser()
ap.add_argument('--spinup', type=float, default=600.0, help='spin-up time (time units h/U, U = 1; 24 per h/u_tau)')
ap.add_argument('--bubbly', type=float, default=1000.0, help='duration of the bubbly runs after the spin-up')
ap.add_argument('--model', default='CUDA', choices=['CUDA', 'HIP', 'OpenCL'])
ap.add_argument('--seed', type=int, default=1)
args = ap.parse_args()

LX, LY, LZ = math.pi, 2.0, math.pi / 2
NU = 1.0 / 6000.0
RET = 250.0
BETA = -NU ** 2 * RET ** 2          # rho_l = 1, h = 1
UTAU = math.sqrt(-BETA)
D0, D1 = 0.16, 0.44


def place(sizes, seed):
    """random sequential addition; periodic in x and z, at least 0.25 d from the walls, gap of 0.25 of the smaller d"""
    rng = random.Random(seed)
    pts = []
    for d in sizes:
        for _ in range(1000000):
            r = d / 2
            p = (rng.uniform(-LX / 2, LX / 2), rng.uniform(-1 + r + 0.25 * d, 1 - r - 0.25 * d), rng.uniform(-LZ / 2, LZ / 2))
            ok = True
            for (q, dq) in pts:
                dx = p[0] - q[0]; dx -= LX * round(dx / LX)
                dz = p[2] - q[2]; dz -= LZ * round(dz / LZ)
                dy = p[1] - q[1]
                if dx * dx + dy * dy + dz * dz < (0.5 * (d + dq) + 0.25 * min(d, dq)) ** 2:
                    ok = False; break
            if ok:
                pts.append((p, d)); break
        else:
            raise RuntimeError('cannot place the bubbles')
    return pts


def header(tag, bubbles):
    rng = random.Random(args.seed + 7)
    fn = f'data/mpsBubblyChannel3D_{tag}.h'
    vol = sum(math.pi * d ** 3 / 6 for _, d in bubbles)
    L = []
    L.append(f'''/* Turbulent bubbly upflow in a vertical channel (Lu & Tryggvason 2013), written by
   paperSetup/bubblyChannel3D/make_setups.py: x streamwise (up), y wall-normal (walls at y = -1, 1), z spanwise; box
   x in [-pi/2, pi/2], z in [-pi/4, pi/4], periodic in x and z. {tag}: {len(bubbles)} bubbles, void fraction
   {vol / (LX * LY * LZ):.4f}. Initial velocity: Reichardt mean profile with u_tau = {UTAU:.6f} (Re+ = {RET:g}, nu = 1/6000)
   plus divergence-free perturbations; p = 0. The perturbations only matter for the single-phase spin-up: the bubbly
   runs restart from its checkpoint and take only the level set from here (RESTART LEVEL SET INITIAL). */
#define MPS_CH_UTAU {UTAU:.10f}
#define MPS_CH_RET {RET:.1f}

// Reichardt's law of the wall, u+ (y+)
dfloat mpsChReichardt(const dfloat yp){{
  return 2.43902439*log(1.0 + 0.41*yp) + 7.8*(1.0 - exp(-yp/11.0) - (yp/11.0)*exp(-yp/3.0));
}}

// perturbation: v, w from psi = sum a (1-y^2)^2 sin(kx x + p) sin(kz z + q) (streamwise vortices, modulated in x)
// and u, v from chi = sum b (1-y^2)^2 cos(kx x + p') sin(kz z + q') (streaks); both divergence free, zero at the walls
void mpsChPerturb(const dfloat x, const dfloat y, const dfloat z, dfloat *up, dfloat *vp, dfloat *wp){{
  const dfloat f = (1.0-y*y)*(1.0-y*y), fy = -4.0*y*(1.0-y*y);
  dfloat u = 0.0, v = 0.0, w = 0.0;''')
    amp = 0.1 * 0.674
    modes = [(m, n) for m in (0, 1, 2) for n in (1, 2, 3)]
    for (m, n) in modes:
        kx, kz = 2 * math.pi * m / LX, 2 * math.pi * n / LZ
        a = amp / kz * rng.uniform(0.5, 1.0)
        p, q = rng.uniform(0, 2 * math.pi), rng.uniform(0, 2 * math.pi)
        # psi: v = d psi/dz, w = -d psi/dy
        L.append(f'  {{ const dfloat sx = sin({kx:.8f}*x + {p:.8f}), sz = sin({kz:.8f}*z + {q:.8f}), cz = cos({kz:.8f}*z + {q:.8f});'
                 f' v += {a:.8e}*f*sx*{kz:.8f}*cz; w -= {a:.8e}*fy*sx*sz; }}' if m > 0 else
                 f'  {{ const dfloat sz = sin({kz:.8f}*z + {q:.8f}), cz = cos({kz:.8f}*z + {q:.8f});'
                 f' v += {a:.8e}*f*{kz:.8f}*cz; w -= {a:.8e}*fy*sz; }}')
        if m > 0:
            b = amp / 2 * rng.uniform(0.5, 1.0)
            p2, q2 = rng.uniform(0, 2 * math.pi), rng.uniform(0, 2 * math.pi)
            # chi: u = d chi/dy, v = -d chi/dx
            L.append(f'  {{ const dfloat cx = cos({kx:.8f}*x + {p2:.8f}), sx = sin({kx:.8f}*x + {p2:.8f}), sz = sin({kz:.8f}*z + {q2:.8f});'
                     f' u += {b:.8e}*fy*cx*sz; v += {b:.8e}*f*{kx:.8f}*sx*sz; }}')
    L.append('  *up = u; *vp = v; *wp = w;\n}\n')
    L.append(f'''// level set: signed distance to the union of the bubbles (minimum image in x and z), or +1 without bubbles
dfloat mpsChDist(const dfloat x, const dfloat y, const dfloat z, const dfloat cx, const dfloat cy, const dfloat cz){{
  dfloat dx = x - cx, dz = z - cz;
  dx -= {LX:.15f}*round(dx/{LX:.15f});
  dz -= {LZ:.15f}*round(dz/{LZ:.15f});
  return sqrt(dx*dx + (y-cy)*(y-cy) + dz*dz);
}}

dfloat mpsChPhi(const dfloat x, const dfloat y, const dfloat z){{
  dfloat d = 1.0;''')
    for (p, d) in bubbles:
        L.append(f'  d = fmin(d, mpsChDist(x, y, z, {p[0]:.8f}, {p[1]:.8f}, {p[2]:.8f}) - {d / 2:.6f});')
    L.append('  return d;\n}\n')
    L.append(r'''// ---- flow (ins) macros ----
#define insInitialConditions3D(nu, t, x, y, z, u, v, w, p)            \
{                                                                     \
  dfloat up_, vp_, wp_;                                               \
  mpsChPerturb(x, y, z, &up_, &vp_, &wp_);                            \
  *(u) = MPS_CH_UTAU*mpsChReichardt(MPS_CH_RET*(1.0 - fabs(y))) + up_;\
  *(v) = vp_;                                                         \
  *(w) = wp_;                                                         \
  *(p) = 0.0;                                                         \
}

/* wall 1 (no slip) */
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
{ *(phi) = mpsChPhi(x, y, z); }

#define mpsLevelSetDirichletConditions3D(bc, t, x, y, z, nx, ny, nz, phiM, phiB) \
{ *(phiB) = phiM; }
''')
    with open(f'{M}/{fn}', 'w') as f:
        f.write('\n'.join(L))
    return fn, vol / (LX * LY * LZ)


def load(f):
    txt = open(f).read()
    return {k: v.strip() for k, v in re.findall(r'^\[([^\]]+)\][^\n]*\n([^\n\[#]*)', txt, re.M)}


base = load(f'{M}/paperSetup/risingBubble/setupRisingBubbleTC1H20Quad2D.rc')
for k in list(base):
    if k.startswith('BOX'):
        base.pop(k)
base.update({'MESH FILE': 'BOX', 'MESH DIMENSION': '3', 'ELEMENT TYPE': '12', 'POLYNOMIAL DEGREE': '4',
             'THREAD MODEL': args.model,
             'DENSITY INSIDE': '0.1', 'DENSITY OUTSIDE': '1.0',
             'VISCOSITY INSIDE': f'{NU:.12g}', 'VISCOSITY OUTSIDE': f'{NU:.12g}', 'SURFACE TENSION': '0.00512',
             'GRAVITY X': '-0.1', 'GRAVITY Y': '0.0', 'GRAVITY Z': '0.0', 'GRAVITY MEAN DENSITY': 'TRUE',
             'DRIVING FORCE X': f'{-BETA:.8g}',
             'BOX DIMX': f'{LX:.15g}', 'BOX DIMY': '2', 'BOX DIMZ': f'{LZ:.15g}',
             'BOX PERIODIC': 'XZ', 'BOX BOUNDARY FLAG': '1', 'BOX RANKS Z': '0',
             'TIME STEP': '0', 'CFL NUMBER': '0.5',
             'PRESSURE SOLVER': 'SPLIT', 'PRESSURE ITERATIONS': '1',
             'VELOCITY DISCRETIZATION': 'IPDG', 'PRESSURE DISCRETIZATION': 'IPDG',
             'OUTPUT TO FILE': 'FALSE', 'OUTPUT INTERFACE': 'TRUE', 'OUTPUT INTERVAL': '1.0', 'OUTPUT FILE STRIDE': '10',
             'PROFILE AXIS': 'Y', 'PROFILE BINS': '100',
             'CHECKPOINT INTERVAL': '50', 'CHECKPOINT WALLTIME': '0'})

hdr_single, _ = header('Single', [])
hdr140, a140 = header('N140', place([D0] * 140, args.seed))
hdr120, a120 = header('N119L1', place([D1] + [D0] * 119, args.seed))
print(f'void fractions: N140 {a140:.4f}, N119L1 {a120:.4f}')

meshes = {'H40': (80, 50, 40, 8), 'H24': (128, 82, 64, 32)}
for mtag, (nx, ny, nz, ranks) in meshes.items():
    K = nx * ny * nz
    common = {'BOX GLOBAL NX': str(nx), 'BOX GLOBAL NY': str(ny), 'BOX GLOBAL NZ': str(nz)}
    spin = f'BubblyChannelSpinup{mtag}'
    runs = [(spin, hdr_single, {'FINAL TIME': f'{args.spinup:g}', 'START TIME': '0'},
             f'single-phase spin-up, to t = {args.spinup:g}')]
    for btag, h in (('N140', hdr140), ('N119L1', hdr120)):
        runs.append((f'BubblyChannel{btag}{mtag}', h,
                     {'FINAL TIME': f'{args.spinup + args.bubbly:g}',
                      'RESTART FILE': f'runs/channel3d/{spin.lower()}/{spin.lower()}_chk',
                      'RESTART LEVEL SET': 'INITIAL'},
                     f'{btag} bubbles placed into the spin-up flow at t = {args.spinup:g}, to t = {args.spinup + args.bubbly:g}'))
    for name, h, upd, com in runs:
        s = dict(base)
        s.update(common); s.update(upd)
        s.update({'DATA FILE': h, 'OUTPUT FILE NAME': f'runs/channel3d/{name.lower()}/{name.lower()}'})
        with open(f'{here}/setup{name}Hex3D.rc', 'w') as f:
            f.write(f'# Bubbly channel (Lu & Tryggvason 2013), {com}; mesh {nx} x {ny} x {nz} = {K} hexes (~{K * 270e3 / 1e9:.0f} GB), '
                    f'{ranks} ranks (the same for all runs on this mesh). Written by make_setups.py\n')
            for k, v in s.items():
                f.write(f'[{k}]\n{v}\n\n')
        print('wrote', f'setup{name}Hex3D.rc')
