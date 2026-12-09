# Two-Level Plate

The plate of the [residual convergence study](../residual-convergence.md) at its own `vnn = 0.25`,
stopped at a fall of 10⁻⁸. Wall times are the solver time without set-up and output. Its 10-cell
height caps the hierarchy at two levels, which caps the gain: this is the least favourable case for
the cycles.

| Configuration | Fine iterations | Wall (s) | Iterations vs nominal | Wall vs nominal |
|---|---:|---:|---:|---:|
| nominal (single grid) | 236 927 | 226 | 1× | 1× |
| IRS | 60 855 | 96 | 3.9× | 2.4× |
| grid sequencing (mg3) | 163 642 | 110 | 1.4× | 2.1× |
| grid sequencing + IRS | 55 523 | 68 | 4.3× | 3.3× |
| **V** | 17 155 | 36 | 14× | 6.3× |
| **W** | 8 890 | 27 | 27× | 8.3× |
| **V + IRS** | 5 023 | 16 | 47× | 14× |
| **W + IRS** | **2 605** | **13** | **91×** | **18×** |
| V, `coarse-iter = 50` | 3 637 | 21 | 65× | 11× |
| V, `coarse-iter = 1` | 105 296 | 124 | 2.3× | 1.8× |

The grid-sequencing rows stop from a first fine-level residual about 60 times smaller, so they end
deeper ([Residual Convergence](../residual-convergence.md)).

On two levels the coarse solve decides the rate:

- W + IRS needs 11 365, 6 172 and 2 605 iterations with `coarse-iter` 2, 4 and 10.
- On two levels W is exactly V with twice the coarse iterations: W with `coarse-iter = 2` reproduces
  V with 4 bit for bit.
- One coarse iteration cripples the cycle.

The wall gains are smaller than the iteration gains because every cycle adds its coarse work and
transfers. On deep hierarchies ([Mesh Independence](mesh-independence.md)) the default `coarse-iter = 10` is already optimal.
