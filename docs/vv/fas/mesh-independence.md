# Mesh Independence

## Grid independence

Unit-square patch case, full hierarchies, `coarse-iter = 10`, a fall of 10⁻¹²:

| Fine mesh | none | W | W + IRS |
|---|---:|---:|---:|
| 32² (3 levels) | 10 627 (5.4 s) | 145 (0.19 s) | 81 (0.17 s) |
| 64² (4 levels) | 41 044 (85 s) | 148 (0.71 s) | 77 (0.57 s) |
| 128² (5 levels) | 158 048 (1 395 s) | 152 (2.8 s) | 77 (2.3 s) |

**The W-cycle count does not grow with the mesh**, the textbook behaviour. At 128² W needs about
1 000× fewer iterations than the single grid and W + IRS about 2 000×; wall time falls 500× to 600×.
W + IRS reduces the residual by 0.34–0.36 per cycle.


## Nonlinear, layered and 3-D cases

| Case | none | cycle | Gain (iterations / wall) |
|---|---:|---:|---:|
| k(T) × 3, c<sub>p</sub>(T) × 2 (64², 3 levels, fall of 10⁻¹⁰) | 32 236 (78 s) | W: 160 (0.90 s) | 201× / 87× |
| Two materials, k × 10, interface on all levels (64², 3 levels, 10⁻¹¹) | 35 118 (83 s) | W: 172 (1.07 s) | 204× / 78× |
| 3-D box 16³ (2 levels, 10⁻¹²) | 2 441 (5.5 s) | V: 200 (0.74 s), W: 143 (0.69 s) | 12–17× / 7.5–8.0× |

At the threshold the fields equal the `none` fields within 1.3 × 10⁻⁶, 7.9 × 10⁻⁸ and
3.1 × 10⁻⁹ K.


## Hard cases

Four configurations built to stress the cycles, all stopped at a fall of 10⁻⁸ with
`coarse-iter = 10` and an immediate descent. Every field is within 1.5 × 10⁻⁴ K of the `none` field.

| Case | none | V | W | W + IRS | W + IRS gain (iterations / wall) |
|---|---:|---:|---:|---:|---:|
| 4 blocks joined by connections (2 × 2 × 32², 3 levels) | 9 681 (20 s) | 183 | 69 | **41** (0.36 s) | 236× / 57× |
| Localised, discontinuous heat source (64², 3 levels) | 28 736 (58 s) | 507 | 142 | **40** (0.30 s) | 718× / 189× |
| 3-D box 32³ (3 levels) | 5 580 (108 s) | 931 | 94 | **47** (2.0 s) | 119× / 53× |
| 3-D box 64³ (4 levels) | not run | — | 95 (21 s) | **48** (15 s) | — |

The W-cycle count barely moves from 32³ to 64³ (94 → 95, 47 → 48): the same mesh independence as in
2-D.

