# Bubble swarm in a fully periodic cube

Many bubbles rising together in a cube that is periodic in all three directions (no walls). Paper section `sec:swarm`.

- **Bubbles**: spheres of diameter D = 1, at random non-overlapping positions (centres at least 1.5 D apart, with periodic
  images; fixed seed), at rest at t = 0.
- **Fluids**: test case 1 of the 3D rising bubble, made dimensionless with D, g and the liquid: ρ 1 / 0.1, μ 1/35 and
  1/350 (Re = 35), σ = 0.1 (Eo = 10), g = 1 in −z, time unit √(D/g). The bubbles are the inside (φ < 0).
- **Gravity in a periodic box**: the pressure cannot carry the hydrostatic gradient, so `GRAVITY MEAN DENSITY TRUE`
  replaces g by g(1 − ⟨ρ⟩/ρ) (⟨ρ⟩ the volume mean density, recomputed every step). Without it the whole mixture
  free-falls.
- **Mesh**: the hex `BOX`, `BOX PERIODIC XYZ`, generated in parallel (no mesh file), cube [−L/2, L/2]³.
- **Numerics**: those of the 3D rising bubble (IPDG velocity and pressure, single-pass split, N = 4, automatic step).
- **Log**: a `swarm` line at every output (every 0.05): void fraction, mean vertical velocity of the gas, of the liquid
  and of the mixture, slip w_gas − w_liquid, mean density, vertical momentum. Interface triangles every 0.5.
  The solver keeps the liquid nearly at rest (w_liquid ≈ 0) rather than the total momentum at zero; in a periodic box
  this is only a choice of frame, and the slip is frame independent.

## Setups (`make_setups.py`, also writes `data/mpsBubbleSwarm3D_N<n>L<L>.h`)

All at void fraction α = 6.5 %, to t = 30 (`--T`).

| setup | bubbles | L/D | h | elements | memory | ranks |
|---|---|---|---|---|---|---|
| `setupBubbleSwarmN1L2H8Hex3D.rc` | 1 | 2 | D/8 | 4 096 | 1.1 GB | 1 (ordered array, reference) |
| `setupBubbleSwarmN8L4H8Hex3D.rc` | 8 | 4 | D/8 | 32 768 | 8.8 GB | 1 |
| `setupBubbleSwarmN64L8H8Hex3D.rc` | 64 | 8 | D/8 | 262 144 | 71 GB | 4 |
| `setupBubbleSwarmN64L8H16Hex3D.rc` | 64 | 8 | D/16 | 2 097 152 | 566 GB | 32 (resolution check) |
| `setupBubbleSwarmN512L16H8Hex3D.rc` | 512 | 16 | D/8 | 2 097 152 | 566 GB | 32 |
| `setupBubbleSwarmLocalN8L4H4Hex3D.rc` | 8 | 4 | D/4 | 4 096 | 1.1 GB | laptop check, to t = 3 |

Memory: about 270 KB per element at N = 4. Ranks above are about 18 GB per 40 GB A100. There is no restart, so the
walltime must cover the whole run. Run the small cases first to measure the time per step, then adjust `WALLTIME`.

## Polaris (account stabCNS)

From `solvers/mps`:

    paperSetup/bubbleSwarm3D/submit_polaris.sh                 # all five production runs
    paperSetup/bubbleSwarm3D/submit_polaris.sh N64L8H8         # one run (default ranks), or: ... N64L8H8 8
    DRYRUN=1 paperSetup/bubbleSwarm3D/submit_polaris.sh        # print the qsub lines only

Jobs up to 10 nodes go to `QUEUE` (default `preemptable`), larger ones to `QUEUE_LARGE` (default `prod`); check the
node limits with `qstat -Q`. `WALLTIME` defaults to 4 h (≤ 4 ranks) and 8 h (32 ranks). Outputs: `runs/swarm3d/<name>/`.

## Figures and table for the paper

Copy `solvers/mps/runs/swarm3d` back and run

    results/swarm3d/make_paper.sh <copy of runs/swarm3d>

- `figures/swarm_series.{pdf,tex}`: mean gas and liquid velocity and slip against t for all runs; the table gives
  α, the averaging window (from t = T/3, env `TAVG`), the mean slip and its standard deviation, Re_b = 35 × slip and the
  ratio to the ordered array.
- `figures/swarm_n<n>_snap.{pdf,png}`: the bubbles at t = 0, 5, 10, 20, 30 (env `SNAPT`), no white margin.

Then uncomment the blocks under `SWARMPLACEHOLDER` in `main.tex` and write the numbers into the text.
