# Paper test cases

One setup file per computation of the paper's two-phase benchmarks and wall-bounded flows. Run from `solvers/mps`
(mesh and data paths are relative to it); each file starts with its run command, e.g.

    ./mpsMain paperSetup/damBreak/setupDamBreakRoundH32Quad2D.rc > <output dir>/dam_h32.log 2>&1

| folder | case (paper section) | setups |
|---|---|---|
| `rayleighTaylor` | Rayleigh-Taylor instability, Saini et al. 2026 (sec:rt) | `setupRayleighTaylorSainiH{25,50,100}N4`, `H50N{3,5}` |
| `risingBubble` | Hysing et al. 2009 TC1/TC2 (sec:hysing) | `TC1H{20,40,80,160}` (h=1/160: field files every 0.5 only), `TC2H{20,40,80,160}` (h=1/40: dt 2.5e-4, h=1/80: CFL 0.0625, h=1/160: CFL 0.03125 on 2 ranks via `run_tc2_h160.sh`, checkpoints every 0.05), `TC2ImplicitH80`, `Eo29Ga2p3H40`, `Eo200Ga70p7H80` |
| `coalescence` | C1-C4 and coaxial bubbles (sec:coalescence) | `CoalescenceInlineH{20,40,80}`, `InlineH40J4`, `CoalescenceObliqueH{20,40,80}`, `BreakingBubbleH{40,80}`, `DropCoalescence{Gap,Touch}H{25,50}`, `MergingBubblesH20` |
| `damBreak` | dam break, Martin & Moyce 1952 (sec:dam) | `RoundH{32,64}` (Navier slip l = 1e6 near contact lines = former local slip, r_c = 0.1); `RoundOuter*` (Navier slip l = h, formerly level set wall slip OUTER); wall condition `RoundNoSlipH32`, `RoundSlipH32`; corner `SharpCornerH32`, `RoundHalfH32` (r_c = 0.05; r_c = 0.1 is `RoundH32`) |
| `damBreakObstacle` | dam break with an obstacle, Koshizuka et al. 1995 (not in the paper since 2026-12-12) | `DamBreakObstacleH32` |
| `scaling` | parallel scaling on Polaris and Aurora (3D Rayleigh-Taylor, timing only, no I/O; see `scaling/README.md`) | `{polaris,aurora}/{strong,weak}/setup{Strong,Weak}<Machine>H<n>P<P>`, written by `make_setups.py` |

The settings of the files with a run log in `results/` were checked against the values the solver printed; the
rising bubble and Rayleigh-Taylor files at other resolutions differ from those only in the mesh, the degree, the output name
and (TC2, h=1/40) the time step. The coalescence files are written by `results/coalescence/make_setups.py`.
Verification, contact line and other development setups stay in `../setups`.
