# Left-handed and opposite-handed blocks

Two tests share this folder.

- **`MirrorLeftHanded`** (`run_mirror.sh`): four decks and their mirror images (one axis negated as text, so that
  every block is numbered left-handed) give the same outputs but the sign of the mirrored coordinate and of the gas
  velocity's component along it. The script's header describes its decks and its planted defects.
- **`OppositeHanded`** (`run_reversed.sh`, and `OppositeHandedMPI` on two ranks): eight decks cut into two blocks, and
  the same cuts with block 2's index running the other way along one axis, so that the two blocks are numbered with
  opposite hands, give the same outputs under the inverse renumbering, within bounds measured from the solver's own
  round-off. The rest of this page is about it.

## The decks

Each committed single-block deck, and `w5` with its node columns bent (below), is cut 2 x 1 by
`test/tools/split_blocks.py`; `--reverse 2:AXIS` writes block 2 with its index along AXIS the other way (its cells and
nodes, its faces normal to AXIS swapped, its records and the partner records of block 1 renumbered).

| Deck | Reversed along | What the cut exercises |
|---|---|---|
| `steady-state/skewed_Plate` | i, j, k | skewed cells: the cross terms of the diffusion across the shared face |
| `numerics-features/skewed_3D` | i, j, k | cells skewed in all three pairs of directions, four cells along k: one step, its time step and fluxes |
| `pyrolysis/darcy/tensor_linear_2d` | i, j, k | the gas pressure with a permeability tensor of x-y entries (pseudo-time solver) |
| `pyrolysis/ablation/smoothing/w5` | i, j, k | the receding wall across both blocks: the shared line recedes, the smoothing windows cross the shared face, the pressure lines (along j) of the two blocks lie side by side |
| `pyrolysis/darcy/sealed_profile/N020` | i, j, k | block 1 has no open face and continues block 2's pressure lines: one group, solved directly |
| `steady-state/multilayer_Slab` | i | an initial field that varies along i (three materials in layers) |
| `pyrolysis/exact/transpiration/N020` | i | an initial field that varies along i (a graded temperature), the pressure model |
| `pyrolysis/ablation/smoothing/w5`, its node columns bent by 0.005 m | i | the receding wall across a curved shared face, which sweeps volume as it recedes: the remap's audit across the shared faces on a pair numbered opposite ways (below) |

Along i (the normal of the shared face) block 1's face 2 meets block 2's face 2; along j and k the connection's index
steps are negated. On `w5` reversed along j the blocks' receding lines run the opposite way; on `sealed_profile`
reversed along i the group's lines continue in the opposite direction; on `w5` reversed along j its side-by-side lines
run the opposite way.

What the axes do not exercise equally: the seven 2-D decks are one cell thick along k; on the four of them reversed
along k the reversal swaps the two node planes, faces 5 and 6 and the sign of the k step, and re-indexes no record and
no cell (every output is the same bit for bit: their k column in the table is 0); `skewed_3D`, four cells along k, is
the deck whose reversal along k re-indexes its records and cells. Every cut is 2 x 1, along i, so every connection's
step matrix is diagonal: a step that mixes the two tangents of a face is not exercised. No deck has probes
(`[FUSS-Probes]`): the splitter's re-indexing of a probe's position is not exercised.

On `skewed_3D` the initial temperature (1300 K) and each block's material are uniform, so cell values left in the old
order along k write the same deck: no check can see that error on it. What it adds along k is the nodes, the records and
faces 5 and 6, and after its one iteration the outputs depend on k: `T` has moved in the 40 of each block's 48 cells
that have a wall face, and `T` and `dt` are not symmetric along k. Run past the deck check along k, the mesh left
unreversed in `ic.tec` and the partner records left unrenumbered are refused at set-up ("Metric tensor: degenerate or
inverted cell"). Three errors of the splitter that write the right deck on the one-cell decks along k write a wrong one
here: the partner cell not renumbered and the own cell index off by one are refused by the splitter's own check, the own
face not swapped, a planted defect of the test (below), by the deck check and, run past it, by the field comparison (`T`
0.47 of its scale against a bound of 5.3e-14, `diagnostic.tec` `E` 2.7 against 2.3e-13). Two still write the right deck
on every deck here: the partner face not swapped along j or k (a cut along i joins faces 1 and 2, which those reversals
leave alone) and a step's row negated as if it were its column.

## The bent receding deck

On `w5` the shared face is the node line at x = 0.1 m, and the line law moves each node along its grid line, which is
straight and lies in the face: the face recedes and sweeps no volume. In one run of the cut reversed along i (serially,
gfortran 12.2.1), over the 445 reads that the remap makes of the second layer of cells across the shared face, the
volume the face sweeps is at most 8.7e-17 of the cell's volume, and the second layer read the wrong way would change a
cell's sum by at most 6.2e-13 units in its last place: on that deck the layer read the wrong way changes no byte of any
file under `OUTPUT/` (both changes below). The eighth deck bends the node columns of `w5` before the cut
(`reversed_floor.py bend`): every node's x becomes x + 0.005 m (y / H)^2, H = 0.05 m the depth, so that every grid line
along j is a parabola whose top node moves by 5 mm. Its shared face is curved and sweeps volume as it recedes: over the
481 reads of one such run on it, the sweep reaches 1.45e-3 of the cell's volume.

What the case pins: the run of the reversed cut ends normally, so the remap's audit across the shared faces (the energy
carried through each shared face cancels between its two blocks) holds on a pair numbered opposite ways whose face
sweeps volume; and its outputs are the plain cut's under the renumbering, within the bounds.

Two deliberate changes of the solver were each built from scratch and run through both tests: the second layer stepped
the wrong way in the copy between the blocks of one process, and in the exchange between ranks. The first stops the
serial run of the reversed cut on that audit at its first iteration, the sum over the connection records at 1.298e4
times its tolerance; the second stops the run on two ranks the same way, at 1450 times. Neither changes a byte of a file
under `OUTPUT/` on the other path, in the seven other decks or in the bent deck's plain cut (on its own path 390 of the
seven decks' 414 files byte for byte, the 24 others their `run.log`, which differ in the build folder's name and the
timing lines): a shared face made of straight receding lines sweeps no volume. Under either change the test's line is
"solver exit status 1": the catch is the solver's audit, and the comparison under the bounds is what catches a defect
that keeps the cancellation.

## The comparison

Every reversed deck is first compared with the plain cut, `INPUT` and `MESH`, exactly, under the renumbering
(`reversed_compare.py --deck`): cells, nodes and records renumbered, each connection record's partner renumbered and its
index steps those the reversal gives, derived in the comparison from the solver's tangent order (`Lib_Ghost.f90`,
`Fill_BC_Ghost_Connection`), not taken from the splitter; every other file byte for byte. Both run (serially, or on two
ranks with the report of every run showing that each rank owns a block), and their outputs are compared by
`reversed_compare.py --bounds=reversed_bounds.txt:DECK`: every Tecplot zone, every row of `seb.txt` and
`bc306-state.dat` (paired by face), every column of `darcy.txt`, `energy-budget.txt` and `residual-history.dat`, the
real numbers of the text lines (`DATASETAUXDATA`, `SOLUTIONTIME`, the minimum thickness) as values of their own
variables. A variable fails when its largest difference over its scale (the largest magnitude it reaches in the plain
run) exceeds its bound; a variable that is zero in the plain run is bounded by its largest difference itself; a variable
without a line in `reversed_bounds.txt` may differ by one unit in its last printed place: two real numbers pass when
they are at most one unit of the last printed digit of the finer of the two apart, counted on the printed digits and not
on floats (so an exact zero against a value below its printed digits fails); any other pair, an integer or a word, must
be the same text, as must the words of a text line, its integers among them.

Every output file is compared, the first output as well as the last. On the transpiration deck the cell values left in
the old order (below) move the temperature of the first output (`field1.tec`) by 2.3e12 times the largest draw and that
of the last output by 8.0e7 times, as the transient forgets its initial field: a comparison of the end state alone would
see an error of the initial field less and less as a run grows longer.

## The bounds

The reversed block does its sums and sweeps in the other order (the metrics, the residual's sums, the line sweeps), so
its results differ from the plain cut's by round-off. An iterative solver stopped on a tolerance may take one sweep
more or less, which moves its results by more than a rounding.

The floor was measured on the plain cut of every deck: eight draws, each with every node coordinate of the source moved
by -1, 0 or +1 unit in the last place before the cut (coordinates exactly zero are not moved: a move would make them
subnormal, which no difference the metrics take can see). Each bound is 100 times the largest difference over the eight
draws, on both compilers measured, for that deck, file and variable. The reversals are not part of the floor: they are
what the test judges, and a bound made from them would contain the judged run's own result, so that a remake after a
defect of the reversed path would absorb it, times 100; they are measured beside the draws (the table). The draws that
moved a sweep count are in the floor: every draw on `tensor_linear_2d` and three of the eight on the bent deck, with
each compiler; none on `w5`. On `tensor_linear_2d` a draw moves 2 to 12 of the 18 rows of `darcy.txt`, by one sweep
each, and both of its reversals move some too (along i 8 rows, along j 4), inside the bounds those draws make; on the
bent deck each of the three moves two of its 50 rows, by two sweeps fewer each (66080 in all against 66084), and its
reversal none; on `w5` no reversal moves one either. The factor 100 is a margin, not a derived number: for the variables
that have a bound it covers compilers that were not measured and the reversals' own round-off (below); it leaves each
planted deck that runs and reaches the comparison (the cell values in the old order, the mesh not reversed, the own face
not swapped) several decades above the bound on at least one variable (the last column), and the side-by-side sign
mutant of `w5` (below), which cannot be a permanent test, up to 110.8 times its bound (the time of the last output; `T`
10.9 times). The slab's `matID`, `k`, `rho` and `cs` have no line, so one unit of their last printed digit at most, and
their values are equal as a property, not as an observation: `matID` is read from the deck, and the solver writes `k`,
`rho` and `cs` as the property table's value at the cell's temperature, `km + (T - Tm)/(Tp - Tm) (kp - km)` between two
rows (`Lib_Solid.f90`), whose rows are equal for each material of this deck, so that the value is the table's whatever
the temperature. A variable without a line in `reversed_bounds.txt` is held to one unit of its last printed digit. Such
are the deck's materials and inputs (`matID`, `k`, `rho`, `rho_s`, `cs`, the wall environment of the receding decks,
`seb.txt` `h_r` and `rhoeUeCH0`; sources and fluxes that are zero), the integer columns other than `darcy.txt`'s
`sweeps` (iteration and block numbers; on the receding decks the surface balance's iteration and clamp counts, which no
draw moved), the numbers of the field files' `DATASETAUXDATA` lines that are integers (grid level, iteration, output
number), and every value no draw moved at its printed digits: values the deck holds fixed (the uniform temperature of
`tensor_linear_2d` and `sealed_profile` and the fields that follow it, the wall temperatures of `skewed_3D` and the
slab, the times of the decks run with a fixed step or to a steady state) and computed ones (the time column of
`residual-history.dat` on the decks whose step a stability limit sets, `darcy.txt` `dp_last` on `w5` and
`tensor_linear_2d`, the residual of `residual-history.dat` on `skewed_3D` and the bent deck, `field3.tec` `rho` on the
transpiration deck). One unit is the size of a round-off flip in the last digit of a value printed with fewer digits
than a double carries (`darcy.txt` prints `resid` and `dp_last` with 9 significant digits, `residual-history.dat` its
columns with 10); a value printed with 17, as the field files print theirs, moves by between 1.1 and 22.3 units of its
last digit for one unit in the last place of the double, so that on a compiler that was not measured such a value may
differ by more than one unit, and a count may differ; the test then fails on that variable; that compiler's floor
(`--floor`) added to the bounds gives the variable a line when one of its draws moves it there too. The cure by a
compiler's floor does not reach an iteration count, which the field files also write as a word (`CYCLE`): a reversed run
that takes another number of iterations fails whatever the bounds. The residual columns are round-off themselves at the
end of a run, and so is the gas outflow of `tensor_linear_2d` (`energy-budget.txt` `M_gas_out`, whose largest value in
the plain run is 1.1e-11), so their bounds are wide: `diagnostic.tec` `E` 0.26 and 0.68 of its scale, `darcy.txt`
`resid` 0.14 to 480, `M_gas_out` 0.71. These columns are in effect not gated. The bounds file also holds the `sweeps`
column of `darcy.txt`, which the floor measures; the test prints those counts and does not bound them.

Eight draws are a sample of the round-off, not its bound: the honest reversal exceeds the largest draw (over both
compilers, the quantity each bound is 100 times) on seven variables, on `sealed_profile` by 1.58 (a column of
`residual-history.dat`), 1.31 (`energy-budget.txt` `M_g`), 1.22 (`p_pg`) and 1.15 (`darcy.txt` `dp_last`), on `w5` along
i and j and on `tensor_linear_2d` along i by up to 1.017. They are listed in the table as they are, and they are why
each bound is a multiple of the floor and not the floor: every honest reversal stays below 0.016 of its bound (the
largest, 0.0154, is the sealed deck's residual column, whose bound rounds 100 times its largest draw up to two digits).
The bounds were measured on RELEASE builds; on builds of the type the public check makes (TESTING, -O2), run serially
with four gfortran compilers (12.2.1 as two distributions build it, 13.3.0 and 15.2.0) and on two ranks with all of them
but 15.2.0, every honest reversal stays below the same 0.016 of its bound (the largest, 0.0154, the same column; the
bent deck's up to 0.0112).

The table: the largest difference over the scale (for the gas velocity across a 2-D deck, zero in the plain run, the
largest difference itself) of the eight draws, of block 2 reversed along i, j and k (0: bit for bit; -: not run), per
compiler, the bound, and the planted defect's value on that variable. `reversed_bounds.txt` holds every variable.

| deck | file | variable | draws 12.2.1 | i 12.2.1 | j 12.2.1 | k 12.2.1 | draws 13.3.0 | i 13.3.0 | j 13.3.0 | k 13.3.0 | bound | planted defect |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| skewed | field.tec | T | 2.7e-16 | 1.4e-16 | 1.4e-16 | 0 | 2.7e-16 | 1.4e-16 | 1.4e-16 | 0 | 2.8e-14 | 6.8e-02 (mesh not reversed in ic.tec) |
| skewed | wall.tec | qw | 4.5e-14 | 4.3e-14 | 4.3e-14 | 0 | 4.5e-14 | 4.3e-14 | 4.3e-14 | 0 | 4.5e-12 | 1.8e+00 (mesh not reversed in ic.tec) |
| skewed | diagnostic.tec | dt | 1.7e-14 | 1.6e-15 | 4.3e-15 | 0 | 1.7e-14 | 1.6e-15 | 4.3e-15 | 0 | 1.7e-12 | 3.4e-15 (mesh not reversed in ic.tec: within the bound) |
| skewed3d | field.tec | T | 5.2e-16 | 1.7e-16 | 1.7e-16 | 1.7e-16 | 5.2e-16 | 1.7e-16 | 1.7e-16 | 1.7e-16 | 5.3e-14 | 4.7e-01 (own face not swapped) |
| skewed3d | wall.tec | qw | 2.5e-15 | 9.5e-16 | 1.4e-15 | 1.3e-15 | 2.5e-15 | 9.5e-16 | 1.4e-15 | 1.3e-15 | 2.6e-13 | 3.3e+00 (own face not swapped) |
| skewed3d | diagnostic.tec | dt | 2.1e-15 | 1.9e-16 | 1.9e-16 | 2.6e-16 | 2.1e-15 | 1.9e-16 | 1.9e-16 | 2.6e-16 | 2.1e-13 | 1.6e-15 (own face not swapped: within the bound) |
| tensor | field.tec | p_pg | 5.5e-15 | 5.2e-15 | 5.1e-15 | 0 | 5.5e-15 | 5.2e-15 | 5.1e-15 | 0 | 5.5e-13 | - |
| tensor | field.tec | u_pg_1 | 1.0e-13 | 9.8e-14 | 9.7e-14 | 0 | 1.0e-13 | 9.8e-14 | 9.7e-14 | 0 | 1.1e-11 | - |
| tensor | field.tec | mdot_pg | 1.1e-13 | 1.2e-13 | 1.1e-13 | 0 | 1.1e-13 | 1.2e-13 | 1.1e-13 | 0 | 1.2e-11 | - |
| w5 | field.tec | T | 7.8e-13 | 7.9e-13 | 7.2e-13 | 0 | 8.0e-13 | 4.7e-13 | 6.3e-13 | 0 | 8.0e-11 | 8.8e-10 (side-by-side sign +1, along j) |
| w5 | field.tec | p_pg | 1.8e-14 | 1.3e-14 | 1.7e-14 | 0 | 1.3e-14 | 5.3e-15 | 5.7e-15 | 0 | 1.9e-12 | 7.1e-12 (side-by-side sign +1, along j) |
| w5 | field.tec | u_pg_1 | 1.1e-10 | 8.5e-11 | 1.0e-10 | 0 | 7.2e-11 | 6.5e-11 | 3.6e-11 | 0 | 1.1e-08 | 1.8e-08 (side-by-side sign +1, along j) |
| w5 | field.tec | y | 2.2e-14 | 1.3e-14 | 3.7e-15 | 0 | 2.2e-14 | 8.0e-15 | 1.2e-14 | 0 | 2.3e-12 | 2.1e-10 (side-by-side sign +1, along j) |
| w5 | wall.tec | Tw | 3.5e-13 | 2.2e-13 | 2.3e-13 | 0 | 3.2e-13 | 2.8e-13 | 2.9e-13 | 0 | 3.5e-11 | 6.4e-10 (side-by-side sign +1, along j) |
| w5 | seb.txt | F | 2.6e-04 | 2.0e-04 | 2.2e-04 | 0 | 2.2e-04 | 2.0e-04 | 2.1e-04 | 0 | 2.7e-02 | 1.8e-04 (side-by-side sign +1, along j: within the bound) |
| w5bent | field.tec | T | 1.5e-12 | 5.1e-13 | - | - | 1.4e-12 | 6.5e-13 | - | - | 1.5e-10 | - |
| w5bent | field.tec | p_pg | 1.1e-14 | 7.3e-15 | - | - | 1.8e-14 | 7.2e-15 | - | - | 1.8e-12 | - |
| w5bent | field.tec | u_pg_1 | 4.3e-11 | 2.6e-11 | - | - | 3.7e-11 | 2.6e-11 | - | - | 4.3e-09 | - |
| w5bent | field.tec | y | 2.0e-13 | 6.4e-15 | - | - | 1.9e-13 | 1.8e-14 | - | - | 2.1e-11 | - |
| w5bent | wall.tec | Tw | 9.9e-13 | 2.7e-13 | - | - | 9.2e-13 | 2.4e-13 | - | - | 9.9e-11 | - |
| w5bent | seb.txt | F | 1.7e-04 | 1.5e-04 | - | - | 1.8e-04 | 1.3e-04 | - | - | 1.8e-02 | - |
| sealed | field.tec | p_pg | 1.9e-14 | 2.4e-14 | 0 | 0 | 1.9e-14 | 2.4e-14 | 0 | 0 | 2.0e-12 | 2.1e-14 (chain sign +1, along i: within the bound; caught by the sweep count, 11272 sweeps against 26) |
| sealed | field.tec | u_pg_1 | 2.6e-14 | 2.6e-14 | 0 | 0 | 2.6e-14 | 2.6e-14 | 0 | 0 | 2.7e-12 | 2.1e-14 (chain sign +1, along i: within the bound) |
| sealed | field.tec | mdot_pg | 4.9e-14 | 3.5e-14 | 0 | 0 | 4.9e-14 | 3.5e-14 | 0 | 0 | 4.9e-12 | 3.0e-14 (chain sign +1, along i: within the bound) |
| slab | field.tec | T | 4.6e-16 | 2.9e-16 | - | - | 4.6e-16 | 2.9e-16 | - | - | 4.7e-14 | 6.3e-02 (cell values in the old order) |
| slab | field.tec | matID | 0 | 0 | - | - | 0 | 0 | - | - | 0 (exact) | 3.3e-01 (cell values in the old order) |
| slab | wall.tec | qw | 5.0e-15 | 0 | - | - | 5.0e-15 | 0 | - | - | 5.0e-13 | 1.0e-01 (cell values in the old order) |
| transpiration | field1.tec | T | 1.2e-15 | 5.0e-16 | - | - | 1.2e-15 | 3.3e-16 | - | - | 1.2e-13 | 2.7e-03 (cell values in the old order) |
| transpiration | field.tec | T | 1.2e-15 | 5.0e-16 | - | - | 1.0e-15 | 3.3e-16 | - | - | 1.2e-13 | 9.3e-08 (cell values in the old order) |
| transpiration | field.tec | p_pg | 3.9e-15 | 4.8e-15 | - | - | 4.8e-15 | 8.7e-16 | - | - | 4.8e-13 | 5.1e-09 (cell values in the old order) |
| transpiration | field.tec | u_pg_1 | 1.6e-14 | 1.7e-14 | - | - | 1.8e-14 | 6.5e-15 | - | - | 1.8e-12 | 2.2e-08 (cell values in the old order) |

The tensor deck and `w5` along i have no permanent planted defect that reaches the comparison: every deliberate error of
the reversal run on them was refused by the solver, at set-up or at the first mesh step (the mesh torn at the shared
face). On `skewed_3D` two errors of the splitter run: the own face not swapped along j or k, planted along k (the last
column), and the records not grouped by face, each refused by the deck check before the run and by the field comparison
after it. The two sign defects of the pressure groups are solver mutations, so they cannot be permanent tests; each was
built once (gfortran 12.2.1, release) and run on every deck and reversal, and through the serial test:

- the sign of a continued chain taken as +1 whatever face the partner enters by (`sealed_profile` and the transpiration
  deck, every cut): the link back from block 2 enters block 1 by its face 2 in every cut, so `Setup_Groups` finds the
  chain inconsistent and dissolves the group; `darcy.txt` then counts 11264 sweeps in the plain cut and 11272 reversed
  along i on `sealed_profile`, instead of 26, and 493704 and 493710 on the transpiration deck, instead of 6490; no run
  of the six other decks changes a byte. Every variable with a line stays inside its bound; the comparison of the
  transpiration deck reversed along i fails on one without a line: `field3.tec` `rho` differs in 6 of its 40 values,
  each by more than one unit of its last printed digit (up to 6 units, 2.0e-16 of its scale). The sweep count, which the
  deck fixes, catches the defect in every run of the two decks, in the plain cut already: the serial test stops at
  `sealed_profile`'s plain cut ("a count the deck fixes").
- the side-by-side sign taken as +1 (`w5` reversed along j; no other run changes a byte): 61 variables leave their
  bounds, the fields among them (`field.tec` `T` at 10.9 times its bound, `y` at 91 times: the table), the time of the
  last output at 2.99e-9 against 2.7e-11, and two variables without a line, each by more than one unit of its last
  printed digit: the last sweep's correction of each step (`darcy.txt` `dp_last`), by 0.36 of its scale, and the time
  column of `residual-history.dat`, by 2.5e-9 of its scale (up to 11 units); the serial test fails there ("the reversed
  run is not the plain run renumbered"). The record of the partner's second face entry then disagrees with the first
  one's offset, and `Setup_Groups` dissolves the group: a wrong sign gives no group, not a wrong one: a build that never
  forms such groups writes the same rows of `darcy.txt` on this cut (50 of 50), and on the plain cut the mutant writes
  the honest rows (50 of 50). On this deck the solve takes fewer sweeps without the side-by-side group in every cut:
  such a build takes 44700 in all on the plain cut and along i and k, 44702 along j, against 47210. It does not pass
  this test with these bounds: its sweep totals differ between the plain cut and the reversal along j (44700, 44702) and
  on the bent deck (95502, 95500), not along i. Its witnesses are, along j, the fields (57 variables fail, `field.tec`
  `T` at 3.7 times its bound); on the bent deck, the residual column of its residual history, a variable without a line,
  by more than one unit of its last printed digit in 6 of its 25 rows (up to 3 units). Along i it passes: there it
  differs only in the last-sweep column, `darcy.txt` `dp_last`, by one unit of its last printed digit in 2 of its 50
  rows, which a variable without a line may differ by; on the bent deck its time column differs by one unit too (6
  rows). The first failure the serial test reports is the one along j. The regression baseline (`test/baseline`), as it
  stands at this test, pins the groups as well: a build that never forms them moves 15 of its rows, in three cases
  (`ablation/periodic_receding`, `darcy/mass_balance_1d_2x`, `darcy/periodic_static`); that comparison is
  `test/run_regression.sh`, which ctest does not register. Every run takes hundreds of sweeps in every step and block:
  with the group 578 to 1052, 47210 in all (every cut; the total with both compilers), without it 503 to 998, 44700 in
  all and 44702 along j: the group's correction does not solve a step directly, it changes the path of the iteration,
  and so the sweep at which the tolerance is met and its correction (at step 7, 3.61e-4 of the reference pressure with
  the group, 2.22e-4 without). No row has a sweep count that the method fixes, so no count can pin this sign; the fields
  and the last-sweep column are its witnesses.

## The counts

The deck fixes the iterations of `skewed_3D` (1), `tensor_linear_2d` (9) and `sealed_profile` (13) and, in
`sealed_profile` and the transpiration deck, the single sweep of each step's directly solved group (1-D pressure lines
continued across the shared face: one group, whose lagged system one sweep solves exactly; the residual after it, in the
plain cut and the cut reversed along i, stays below 0.13 and 0.083 of the tolerance): every `darcy.txt` row must hold 1.
These are gated exactly in every run of those decks. The other counts are decided by a threshold: the iterations of the
skewed plate (2471) and the slab (64200) by the residual threshold, the steps of `w5` and of the bent deck (25 each) and
of the transpiration deck (3245) by the time reached with a step that the stability limit sets, the sweeps of the
pseudo-time solver (`tensor_linear_2d`) and of the line solver of `w5` and of the bent deck by the solver's tolerance,
and on the receding decks the surface balance's iterations by its own (`seb.txt` `iter`, beside its clamp counts
`nclamp_*`). The comparison prints, and does not gate, the rows of `residual-history.dat` (one per iteration) and of
`darcy.txt` (one per iteration and block; a run whose rows differ in number is compared on everything but these two
files) and the `sweeps` column of `darcy.txt`. The iterations and steps are gated all the same: each field file writes
its iteration in its `DATASETAUXDATA` lines, in `CYCLE` as a word, which must be the same, and in `FUSS_ITERATION` as a
value without a line, and the steady decks write minus it as a real number in `SOLUTIONTIME`, a value without a line
too: both with 17 significant digits, so that one iteration more or less is at least 10^12 units of their last printed
digit for a count below 10^5 (the largest count of these decks is 64200), and a run that takes another number of them
fails there. The surface balance's counts are integer columns without a line, which must be the same text. Only the
sweeps go ungated.

## The planted defects

Each is refused on its own line of the test's output:

- the splitter: an axis that is not i, j or k; a block outside the cut; no axis; two `--reverse`; a `307` face in the
  reversed block; a pyrolysis outflow direction; a periodic face `201`. Nothing is written.
- the bend, in the serial test, each on an input that no other of its refusals rejects (`w5`, or a copy of it with one
  defect): an amplitude that is not a finite number (`inf`, `nan`); a deck without `INPUT/ic.tec`; a `MESH/mesh.tec`
  whose coordinate strings differ from `INPUT/ic.tec`'s; a coordinate not written as ' %.15E'; a deck whose largest y
  is 0. Nothing is written.
- the comparison, on copies of the outputs of the skewed plate, `sealed_profile` and `w5` (one defect each):
  - values: a value three bounds off (refused) and one 0.3 bound off (accepted); a gas velocity three absolute bounds
    off; a variable zero in the plain run and without a bound; one iteration fewer (printed, accepted); a value without
    a line one unit of its last printed digit off (accepted) and two units off (refused); an exact zero against a value
    below its printed digits (refused); an integer one off (refused); one unit off in a value given a line that bounds
    it below that (refused by its bound); an integer `SOLUTIONTIME` that differs (printed and accepted under the bounds,
    refused without them);
  - NaN: in a zone; as the `SOLUTIONTIME` of the reversed run's zone, and of both runs' zones; a `SOLUTIONTIME` that is
    not a number; a nan in a text line of both runs; in a table of rows; in a table by face;
  - files: a file of the plain run only; a file of the reversed run only; a file the bounds name, in neither run;
  - text lines: a word of a text line; one text line more;
  - zones: a zone fewer; a zone renamed; a zone line that differs; `SOLUTIONTIME` on one side only; a value fewer in
    one run's zone; a value fewer in both runs' zone (fewer values than its variables need);
  - tables: a row fewer, a value fewer in a row, no row in both runs (a table of rows); a row fewer, a row's face, a
    value fewer in a row (a table by face); a table by face without its block's zone;
  - the arguments: an axis that is not i, j or k; a folder missing; two empty folders; a line of the bounds file of
    four fields; a bound that is not a finite number; a deck the bounds file does not name.
- the deck check, on copies of the skewed plate's reversed deck: a record fewer; records out of order; a record's
  cell; a record's type; a record's data line; the initial field's time; a byte of another file; a coordinate of
  `MESH`.
- the counts: a second sweep in one step of `sealed_profile`; a fourteenth iteration of it, through the loop's own count
  check ("a count the deck fixes"); its last iteration missing from `darcy.txt`; a second sweep in the last step of the
  transpiration deck, whose iterations are not gated.
- the run: a solver that exits 3; one that exits 0 and writes nothing. The set-up check: a deck the solver runs; a
  deck it refuses with another text.
- decks reversed wrong: the reversed block's cell values left in the old order (the slab and the transpiration deck: the
  deck check refuses it before any run, with the count of its differing tokens; the slab's deck also runs, and its
  material number, conductivity, density and heat capacity, copies of the deck's materials, must differ; the
  temperatures' catch in the run is the measured one of the table, not asserted); the reversed block's mesh not reversed
  in `INPUT/ic.tec`, which the solver reads (the skewed plate along i: it runs, and the loop's own comparison refuses
  it, "the reversed run is not the plain run renumbered"); the reversed block's own faces 5 and 6 left with their names
  along k, their records renumbered (`skewed_3D`: the deck check refuses it; it runs, and the loop's own comparison
  refuses it); the partner records not renumbered (the skewed plate along i), the index steps not negated (along j), the
  other tangent's step negated instead of the one along the axis (the skewed plate along j and k, `skewed_3D` along k):
  each refused by the deck check and by the solver's set-up.

Check lines without a planted defect: a table's or a plain file's differing tokens and an iteration log's differing row
count, which fail only without bounds (the deck check's mode: a deck holds no table, and its files other than `bc.txt`
and the Tecplot ones are compared byte for byte); of the arguments' refusal (the usage text) only the axis is planted,
not two `--bounds`, `--bounds` with `--deck` or a block that is not a number; the run's refusal of a rank without a
block, under `--mpi` (`owns_all.py`'s own refusals are planted in `run_mirror.sh`; this call could be planted only on
two ranks, with a stub solver writing a report in which one rank owns both blocks); the bend's refusals of a deck that
is not one block of x y z (the layout it shares with the draws); the floor's refusals (a null draw that moved, a
variable whose kind differs between the compilers), since the floor is not a test. Not pinned either: a table by face
(`seb.txt`, `bc306-state.dat`) with no row in either run passes; the solver's refusal of a receding node whose periodic
image lies on a line of another length, beyond its tolerance (`Mod_Recession.f90`), has no demonstration. The bend's
read-back is the tool's own check, not a refusal of an input: each file it writes is read back and compared with the
text it computed and with the source, so no deck can reach it; only a defect of the tool's own writing would.

## Remaking the bounds and the table

```bash
bash run_reversed.sh . /tmp/floor-work <FUSS binary> --floor <out>            # once per compiler, serial
python3 reversed_floor.py bounds <out 1> <out 2> > reversed_bounds.txt
python3 reversed_floor.py table <out 1> <out 2> --extra=<mutants>             # the table above
```

`--floor` runs, for each deck, the null draw (the rewriting alone, which must move nothing), the eight draws, the
reversals and the planted decks that run, each compared with the plain cut (`reversed_compare.py --measure`), and
collects them in `<out>/floor.txt`. The bounds, and the table's bound column, are made from the eight draws alone; the
reversals and the planted decks are measured for the table's other columns. It is not a test and is not registered. The
mutants' values and the notes on the planted defects' cells (`--extra`, lines `deck file variable value description`)
are the two scratch runs above and the cells marked within the bound.
