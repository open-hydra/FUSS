# Difficult Meshes

## Chimera (overset blocks)

The `chimera_mg` case: two overlapping blocks (112 × 16 and 104 × 12 cells, 0.09 m overlap,
different spacing in both directions), with chimera donors on all three levels. Stopped at a fall of
10⁻⁸ at the case's `vnn = 0.25`.

| Check | Result |
|---|---|
| V and W: 1 process against 2 ranks (one block per rank, donors across ranks on every level) | bit-identical |
| Field against `none` | V: 4.0 × 10⁻⁵ K, W: 4.1 × 10⁻⁵ K |
| Halved or dropped updates (`FAS:` reports) | none |
| Iterations (wall) | none 9 153 (10.5 s); V 1 914 (2.0 s); **W 1 241 (0.74 s)** |

**W is safe with chimera.** It converges faster than V, bit-reproducibly across ranks, with no
halved update. The FAS transfers never read a chimera receiver (see
[The FAS Cycle](../../theory/numerics/time/multigrid/fas-cycle.md#where-the-cycle-needs-help)).


## Material jumps inside a block

**The four-layer liner converges in every configuration.** The liner has material jumps inside its
blocks, from k = 300 to 15 W/(m·K), on cells of aspect ratio 12.5, with hard convective walls (hot
side T<sub>ref</sub> 3000 → 1500 K along the wall, cold side h = 10⁴ W/(m²·K)).

No key needs setting: why is in [The FAS Cycle](../../theory/numerics/time/multigrid/fas-cycle.md#where-the-cycle-needs-help).

Measured on the one-block liner (RK3, `cons`, 4 levels, a fall of 10⁻⁸):

| Configuration | Result |
|---|---|
| Field against a reference with one block per layer | 1.2 × 10⁻⁸ K |
| none, `vnn = 0.6` | converges: 153 677 iterations, 807 s |
| none, stability limit | `vnn = 0.625` stable, `0.65` fails at iteration 91: the RK3 limit is 0.628 |
| IRS, `vnn = 1.0` | converges, slowly: 94 682 iterations, 774 s |
| W, `vnn = 0.5` / `0.6` | 808 iterations (12 s) / 684 (9.8 s) |
| W + IRS, `vnn = 0.5` | 1 267 iterations (25 s), no halved update |

The two-block `multimat_liner` case converges in all six configurations of the
[first table](index.md#six-configurations-on-four-cases), without a single halved update.


## Anisotropic cells

**On cells of aspect ratio 100 the cycles cost more than the single grid.** The case is
`anisotropic_Plate`: 128 × 16 cells on 1 m × 1.25 mm, 3 levels, an exact linear solution.

| Configuration | Iterations (fall of 10⁻¹⁰) | Wall (s) | Lowest residual (iterations run) |
|---|---:|---:|---:|
| none | 1 022 | 1.0 | 7.9 × 10⁻¹³ (400 000) |
| IRS | 565 | 1.0 | 3.5 × 10⁻¹² (400 000) |
| V | 749 | 1.3 | 3.9 × 10⁻¹² (100 000) |
| W | 749 | 2.3 | 3.9 × 10⁻¹² (100 000) |
| V + IRS | 680 | 2.1 | 8.0 × 10⁻¹³ (100 000) |
| W + IRS | 682 | 3.1 | 1.1 × 10⁻¹² (100 000) |

The last column is the round-off floor, reached by continuing each run for the iterations shown.

**V and W need the same iterations, and IRS alone needs the fewest.** The coarse correction is the bottleneck,
not the cycle shape, and the threshold is reached early: both are explained in
[The FAS Cycle](../../theory/numerics/time/multigrid/fas-cycle.md#where-the-cycle-needs-help).


## Deep V without IRS

**V without IRS on four or more levels can stall** ([why](../../theory/numerics/time/multigrid/fas-cycle.md#where-the-cycle-needs-help)); the four-level
liner runs it to convergence all the same, and W or IRS converge in every case above.

