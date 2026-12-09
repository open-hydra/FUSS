# Multigrid Cycles (FAS)

Multigrid cycles reach the same converged field in far less computing time. These pages measure by how much, and
where they do not: the method is in [The FAS Cycle](../../theory/numerics/time/multigrid/fas-cycle.md), the settings
in [Multigrid and FAS](../../user/advanced/multigrid.md).

| Page | What it measures |
|---|---|
| this page | six configurations (single grid, IRS, V, W, each cycle with IRS) on four cases |
| [Two-Level Plate](two-level-plate.md) | the least favourable hierarchy, where the coarse solve sets the rate |
| [Mesh Independence](mesh-independence.md) | full hierarchies from 32² to 128², nonlinear, layered and 3-D cases, hard cases |
| [Difficult Meshes](difficult-meshes.md) | chimera blocks, material jumps inside a block, anisotropic cells, deep V without IRS |

How to read the numbers:

- **Iterations** are fine-level iterations, as the residual history counts them. Under a cycle they advance by
  `pre-iter + post-iter` per cycle. They are deterministic: every repetition gives the same count.
- **Wall times** come from one core per run on a shared, loaded node. Repeated runs differ by up to 1.9×. Compare
  them within one table, not across machines.
- Every run stops when its residual has fallen by the stated factor from its first value on the finest level.

## Six configurations on four cases

Four cases of `test/numerics-features/`:

| Case | Mesh | Levels |
|---|---|---|
| plate | two materials, 2 blocks of 100 × 10 cells joined by a connection | 2 |
| liner | four-layer wall, 64 × 128 cells of 0.31 × 3.9 mm in 2 blocks, material jumps inside the blocks (k = 5 / 300 / 15 / 150 W/mK), convective walls | 4 |
| chimera | two overlapping blocks (112 × 16 and 104 × 12 cells), chimera donors on every level | 3 |
| anisotropic | 128 × 16 cells of aspect ratio 100, one material | 3 |

All runs use RK3 and `cons`, stop at a fall of 10⁻¹⁰, and descend at once (one iteration per coarse
level). Without IRS `vnn = 0.5`; with IRS `vnn = 1.0`, `irs-beta = 0.5`. The cycles use the default
`pre-iter = 2`, `post-iter = 1`, `coarse-iter = 10`.

![Residual against fine-level iterations, six configurations on four cases](../images/fas-cycles-convergence-iterations.png)

*Residual against fine-level iterations. Colour is the cycle (blue `none`, orange `v`, green `w`);
dashed lines add IRS. Top row: full range; bottom row: the range of the four cycles. The numbers at
top right are the iterations at which each run ends.*

![Residual against wall time, six configurations on four cases](../images/fas-cycles-convergence-time.png)

*The same histories against wall time (set-up, iterations and output, spread uniformly over the
iterations). The times carry the noise of a loaded node; the iteration counts do not.*

Iterations to a fall of 10⁻¹⁰ (wall time in s):

| Configuration | plate | liner | chimera | anisotropic |
|---|---:|---:|---:|---:|
| none | 166 578 (184) | 244 325 (1 266) | 9 209 (12.8) | 1 022 (1.0) |
| IRS | 84 215 (142) | 123 712 (995) | 4 679 (11.9) | 565 (1.0) |
| V | 12 264 (27) | 2 020 (17.8) | 178 (0.6) | 749 (1.3) |
| W | 6 355 (20) | 2 061 (28.7) | 77 (0.6) | 749 (2.3) |
| V + IRS | 6 656 (21) | 2 704 (34.2) | 99 (0.6) | 680 (2.1) |
| **W + IRS** | **3 449 (17)** | **2 521 (49.5)** | **71 (0.6)** | **682 (3.1)** |
| W + IRS against none, iterations / wall | 48× / 11× | 97× / 26× | 130× / 21× | 1.5× / 0.3× |

- **Every cycle beats the single grid by 14× to 130× in iterations** and 7× to 71× in time on the
  three isotropic cases. IRS alone halves the single-grid count.
- **W + IRS needs the fewest iterations on the plate and the chimera case.** There the order
  none > IRS > V > W holds, and IRS helps every cycle.
- **On the liner the four cycles end within 700 iterations of each other**, and plain V needs the
  fewest. Neither W nor IRS lowers the count on this four-level, two-block hierarchy.
- **Wall time follows iterations only where a cycle is cheap.** W visits its coarse levels twice,
  and IRS adds two Jacobi sweeps per stage. On the liner V is fastest on the clock: 17.8 s against
  49.5 s for W + IRS and 1 266 s for the single grid.
- **On the anisotropic plate nothing pays** ([Anisotropic cells](difficult-meshes.md#anisotropic-cells)).


## Reproducibility

- **Ranks and threads.** Under cycles, 1×4, 2×1, 2×4, 4×1 and 4×4 (ranks × threads) write the files
  of 1×1, bit for bit, on five cases (`fas_w_irs`, chimera W, the liner W + IRS, the 128² plate
  W + IRS, the 16³ box W): 25 of 25 layouts.
- **Restart.** A V run stopped and restarted reproduces the uninterrupted field to the last bit.


To reproduce the two figures, see `test/numerics-features/convergence_figure/README.md`.
