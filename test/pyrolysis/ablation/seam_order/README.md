# The order of the pyrolysis remap across a face two blocks share

Gate `seam_order` of `run_physics_gates.sh`. It has no deck of its own: `generate.py` writes each level into the gate's
work folder. Two blocks of N x N cells (N = 16, 32, 64) side by side, whose grid lines along j are one bowed curve, the
shared face (a 101 pair) among them; an ablating wall 306 on the high j faces recedes at one rate for every level, so
every j line, the shared face's included, sweeps a volume. TACOT under type 2 with its kinetics frozen. The levels are
judged at one time, N16's end time, the finer levels interpolated to it (`verify.py`'s docstring).

The gate runs two legs:

- **The gas flows** (`generate.py DIR N`, `verify.py DIR16 DIR32 DIR64`): the permeability times `K_FACTOR`. The
  self-convergence of p_pg and T, as the maximum over N16's two cells on each side of the shared face (rows 3 .. 14)
  and the cells under them, must be of second order (conv_rule's band, 1.6 .. 2.4). It is the witness of the remap's
  order with the shared face in it: a first-order remap fails it. It does not see a defect of the shared face's own
  values that both blocks commit alike: measured with a deliberate defect (below), which passes it; the reason
  offered is that what one cell gains the cell across loses, and the Darcy flow relaxes it.
- **The gas held still** (`generate.py DIR N ... --gas-frozen`, `verify.py --frozen DIR16 DIR32 DIR64`): the
  permeability times `K_FACTOR_FROZEN`, and the molar mass of the gas table a straight line below 1000 K (its slope
  breaks would otherwise put a jump of the pressure gradient inside a cell). p_pg is judged by the mean of the error
  over the shared face's own columns (one on each side, the same rows), T as in the first leg. That mean keeps the
  order of a defect of the shared face: an error of order one there reads about 0, an error of the size of a cell
  about 1.

## The order of the reconstruction at a smooth extremum

The second-order remap reconstructs each field over the swept slab with the van Leer slope, limited: at an extremum
along the line it reconstructs, the slope is 0. Hence:

- second order in the maximum norm where the reconstructed fields are monotone along the swept lines, or where
  something diffuses them (conduction the temperature, the Darcy flow the gas);
- first order in the maximum norm at a smooth extremum of a field nothing diffuses;
- second order in the mean there.

On this deck every j line has its largest x at the bow's apex, so every field that depends on x has a smooth extremum
along every swept line. With the gas still, the storage coefficient of the gas (eta_st) is such a field: the maximum of
the pressure error over the first leg's cells converges at about first order there, which is why the second leg judges
the mean over the shared face's columns, of which those rows are a share that halves at each level.

## Measured

Orders at the recession of 5 % of the slab's height by 0.74 s, each from the three levels (the errors of N16 against
N32 and of N32 against N64), measured on runs of the gate's decks with the remap of first order (before the
second-order remap), with the second-order remap, and with the second-order remap carrying a deliberate defect (the
gas-history slopes dropped where a value came from the neighbour block's rows):

| | first leg: p_pg (maximum), T (maximum) | second leg: p_pg (mean over the shared face's columns), T (maximum) |
|---|---|---|
| the remap of first order | 1.116, 1.039 | -0.135 (the errors grow), 1.039 |
| the second-order remap | 1.965, 2.204 | 2.117, 2.204 |
| the deliberate defect | 2.014 (passes), 2.204 | 0.170 (fails), 2.204 |

With the gas still, where the limiter sets the slope to 0 at the extremum (above), the maximum of the pressure error
converges at about first order; the mean over the shared face's columns converges at second order: 2.117, the gate's
print.
