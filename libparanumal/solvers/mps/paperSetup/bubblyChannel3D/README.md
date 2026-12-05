# Turbulent bubbly upflow in a vertical channel (Lu & Tryggvason 2013, J. Fluid Mech. 732, 166–189)

All parameters from table 1 and section 2 of the paper (pdfs/dynamics-of-nearly-spherical-bubbles-in-a-turbulent-channel-upflow.pdf):

| quantity | value |
|---|---|
| domain (streamwise × wall-normal × spanwise) | π × 2 × π/2, half-width h = 1, periodic in x and z, no-slip walls y = ±1 |
| liquid / bubbles | ρ 1 / 0.1, μ 1/6000 / 1/6000, σ = 0.00512, g = 0.1 (in −x, flow upward in +x) |
| driving | β = −ρ ν² Re+²/h³ = −0.001736 (Re+ = 250), eq. (2.1): −β e_x + (ρ − ρ_av) g |
| bubbles | 140 of d = 0.16 (Eo 0.5), or 119 small and one of d = 0.44 (Eo 3.78); α = 0.0304; Mo = 5.75e-10 |
| expected | core gas fraction 0.0107 (eq. 3.1), wall layer 0.1317 (eq. 3.2); single-phase bulk velocity 0.674 |

In mps: `DRIVING FORCE X 0.001736` (= −β, enters as f/ρ), `GRAVITY X −0.1` with `GRAVITY MEAN DENSITY TRUE`
(removes ρ_av g), hex `BOX` mesh centred at the origin with `BOX PERIODIC XZ` and walls (flag 1) at y = ±1.

## Procedure

As in the paper, a single-phase turbulent flow at the same β comes first, and the bubbles are placed into it:

1. `setupBubblyChannelSpinup<M>Hex3D.rc`: no bubbles (φ = 1, empty band); Reichardt mean profile (bulk 0.684) plus
   divergence-free perturbations (streamwise vortices and streaks, 10 % of the bulk velocity); to t = 600 (25 h/u_τ).
2. `setupBubblyChannelN140<M>Hex3D.rc`, `setupBubblyChannelN119L1<M>Hex3D.rc`: restart from the spin-up checkpoint
   with `RESTART LEVEL SET INITIAL` (bubbles at random positions, at least 0.25 d from the walls and from each other);
   to t = 1600. The paper averages over "several hundred time units" after an approximate steady state.

| mesh M | elements (x × y × z) | h | memory | ranks |
|---|---|---|---|---|
| H40 | 80 × 50 × 40 = 160 000 | 0.039 (10 wall units, node spacing ~2.5) | 43 GB | 8 |
| H24 | 128 × 82 × 64 = 671 744 | 0.0245 (6 wall units, node spacing ~1.5 as their grid) | 181 GB | 32 |

All runs on one mesh must use the same number of ranks (the checkpoints are per rank).

## Polaris (from `solvers/mps`)

    paperSetup/bubblyChannel3D/submit_polaris.sh spinup H40               # first job
    CONTINUE=1 paperSetup/bubblyChannel3D/submit_polaris.sh spinup H40    # repeat until t = 600 is reached
    paperSetup/bubblyChannel3D/submit_polaris.sh N140 H40                 # checks that the spin-up is finished
    paperSetup/bubblyChannel3D/submit_polaris.sh N119L1 H40
    CONTINUE=1 paperSetup/bubblyChannel3D/submit_polaris.sh N140 H40      # repeat until t = 1600

Each job (default `WALLTIME` 6 h) writes a checkpoint every 50 time units and, 15 minutes before its walltime, writes
one and stops (`CHECKPOINT WALLTIME`); `CONTINUE=1` restarts from the run's own last checkpoint. Logs and the
probe/profile files are appended. The time step is the automatic one (CFL 0.5), about 8e-4 on H40 and 5e-4 on H24,
so 1000 time units are about 1.3 M and 2 M steps: measure the time per step in the first job and plan the number of
jobs from it.

Outputs `runs/channel3d/<name>/`: log (every time unit, with the line "swarm": void fraction, gas/liquid/mixture
velocity along x = bulk velocity), `<name>_profiles.txt` (wall-normal profiles every time unit, 100 bins: gas fraction,
mean and liquid velocities, liquid second moments), interface triangles every 10 time units, checkpoints.

## Figures for the paper

    results/channel3d/make_paper.sh <copy of runs/channel3d> h40 1100 1600

writes `figures/channel_{void,velocity,stress,series}.pdf` (and `channel_sp_*` for the single-phase flow) and prints the
core and wall-layer gas fractions and the bulk velocities against the predictions.

## Checks (laptop, CPU, 8 × 8 × 4 elements)

Spin-up with an empty band, checkpoint, restart with 140 bubbles from the initial condition, profiles and the swarm
line work. The mesh is far too coarse for the bubbles (they are smaller than an element and lose volume), so nothing
physical was checked; the bubbly runs have not been run at a resolving mesh.
