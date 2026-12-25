# Left-handed and opposite-handed blocks

Two tests share this folder.

- **`MirrorLeftHanded`** (`run_mirror.sh`): four decks and their mirror images (one axis negated as text, so that
  every block is numbered left-handed) give the same outputs but the sign of the mirrored coordinate and of the gas
  velocity's component along it. The script's header describes its decks and its planted defects.
- **`OppositeHanded`** (`run_reversed.sh`, and `OppositeHandedMPI` on two ranks): seven decks cut into two blocks, and
  the same cuts with block 2's index running the other way along one axis, so that the two blocks are numbered with
  opposite hands, give the same outputs under the inverse renumbering, within bounds measured from the solver's own
  round-off. The rest of this page is about it.

## The decks

Each committed single-block deck is cut 2 x 1 by `test/tools/split_blocks.py`; `--reverse 2:AXIS` writes block 2 with
its index along AXIS the other way (its cells and nodes, its faces normal to AXIS swapped, its records and the partner
records of block 1 renumbered).

| Deck | Reversed along | What the cut exercises |
|---|---|---|
| `steady-state/skewed_Plate` | i, j, k | skewed cells: the cross terms of the diffusion across the shared face |
| `numerics-features/skewed_3D` | i, j, k | cells skewed in all three pairs of directions, four cells along k: one step, its time step and fluxes |
| `pyrolysis/darcy/tensor_linear_2d` | i, j, k | the gas pressure with a permeability tensor of x-y entries (pseudo-time solver) |
| `pyrolysis/ablation/smoothing/w5` | i, j, k | the receding wall across both blocks: the shared line recedes, the smoothing windows cross the shared face, the pressure lines (along j) of the two blocks lie side by side |
| `pyrolysis/darcy/sealed_profile/N020` | i, j, k | block 1 has no open face and continues block 2's pressure lines: one group, solved directly |
| `steady-state/multilayer_Slab` | i | an initial field that varies along i (three materials in layers) |
| `pyrolysis/exact/transpiration/N020` | i | an initial field that varies along i (a graded temperature), the pressure model |

Along i (the normal of the shared face) block 1's face 2 meets block 2's face 2; along j and k the connection's index
steps are negated. On `w5` reversed along j the blocks' receding lines run the opposite way; on `sealed_profile`
reversed along i the group's lines continue in the opposite direction; on `w5` reversed along j its side-by-side lines
run the opposite way.

What the axes do not exercise equally: the six 2-D decks are one cell thick along k; on the four of them reversed along
k the reversal swaps the two node planes, faces 5 and 6 and the sign of the k step, and re-indexes no record and no cell
(every output is the same bit for bit: their k column in the table is 0); `skewed_3D`, four cells along k, is the deck
whose reversal along k re-indexes its records and cells. Every cut is 2 x 1, along i, so every connection's step matrix
is diagonal: a step that mixes the two tangents of a face is not exercised. No deck has probes (`[FUSS-Probes]`): the
splitter's re-indexing of a probe's position is not exercised.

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
without a bound must be the same text.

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
moved a sweep count are in the floor: on `w5` two of the eight draws take one more sweep in one step with gfortran
12.2.1, one with gfortran 13.3; with gfortran 13.3 the reversal along j itself takes one more, inside the bound the
draws make. The factor 100 is a margin, not a derived number: it covers compilers that were not measured and the
reversals' own round-off (below); it leaves each planted deck that runs and reaches the comparison (the cell values in
the old order, the mesh not reversed, the own face not swapped) several decades above the bound on at least one variable
(the last column). The slab's `matID`, `k`, `rho` and `cs` have no bound and must be the same text, as a property and
not as an observation: `matID` is read from the deck, and the solver writes `k`, `rho` and `cs` as the property table's
value at the cell's temperature, `km + (T - Tm)/(Tp - Tm) (kp - km)` between two rows (`Lib_Solid.f90`), whose rows are
equal for each material of this deck, so that the value is the table's whatever the temperature. The residual columns
are round-off themselves at the end of a run, and so is the gas outflow of `tensor_linear_2d` (`energy-budget.txt`
`M_gas_out`, whose largest value in the plain run is 1.1e-11), so their bounds are wide: `diagnostic.tec` `E` 0.26 and
0.68 of its scale, `darcy.txt` `resid` 0.73 to 480, `M_gas_out` 0.71. These columns are in effect not gated. The bounds
file also holds the `sweeps` column of `darcy.txt`, which the floor measures; the test prints those counts and does not
bound them.

Eight draws are a sample of the round-off, not its bound: the honest reversal exceeds the largest draw (over both
compilers, the quantity each bound is 100 times) on seven variables, on `sealed_profile` by 1.58 (a column of
`residual-history.dat`), 1.31 (`energy-budget.txt` `M_g`), 1.22 (`p_pg`) and 1.15 (`darcy.txt` `dp_last`), on `w5` along
j and on `tensor_linear_2d` along i by up to 1.007. They are listed in the table as they are, and they are why each
bound is a multiple of the floor and not the floor: every honest reversal stays below 0.016 of its bound (the largest,
0.0154, is the sealed deck's residual column, whose bound rounds 100 times its largest draw up to two digits). The
bounds were measured on RELEASE builds; on builds of the type the public check makes (TESTING, -O2), with gfortran
compilers, serially and on two ranks, every honest reversal stays below the same 0.016 of its bound (the largest,
0.0154, the same column).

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
| w5 | field.tec | T | 1.1e-09 | 6.6e-13 | 6.6e-13 | 0 | 1.1e-09 | 6.3e-13 | 1.1e-09 | 0 | 1.2e-07 | 2.4e-09 (side-by-side sign +1: within the bound; caught by darcy.txt dp_last, 0.35) |
| w5 | field.tec | p_pg | 1.5e-12 | 1.1e-14 | 1.5e-14 | 0 | 1.5e-12 | 8.6e-15 | 1.5e-12 | 0 | 1.6e-10 | 1.6e-11 (side-by-side sign +1: within the bound) |
| w5 | field.tec | u_pg_1 | 6.7e-09 | 5.8e-11 | 8.0e-11 | 0 | 6.7e-09 | 6.5e-11 | 6.7e-09 | 0 | 6.7e-07 | 3.3e-07 (side-by-side sign +1: within the bound) |
| w5 | field.tec | y | 3.0e-11 | 3.1e-15 | 6.3e-15 | 0 | 3.0e-11 | 1.4e-14 | 3.0e-11 | 0 | 3.0e-09 | 4.6e-10 (side-by-side sign +1: within the bound) |
| w5 | wall.tec | Tw | 8.2e-10 | 3.4e-13 | 4.6e-13 | 0 | 8.2e-10 | 2.7e-13 | 8.2e-10 | 0 | 8.2e-08 | 1.7e-09 (side-by-side sign +1: within the bound) |
| w5 | seb.txt | F | 8.5e-05 | 7.2e-05 | 5.5e-05 | 0 | 6.8e-05 | 5.5e-05 | 5.9e-05 | 0 | 8.5e-03 | 6.4e-05 (side-by-side sign +1: within the bound) |
| sealed | field.tec | p_pg | 1.9e-14 | 2.4e-14 | 0 | 0 | 1.9e-14 | 2.4e-14 | 0 | 0 | 2.0e-12 | 2.1e-14 (chain sign +1, along i: within the bound; caught by the sweep count, 5636 sweeps against 13) |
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
run once on a scratch build:

- the sign of a continued chain taken as +1 whatever face the partner enters by (`sealed_profile`, plain cut and
  reversed along i): the link back from block 2 enters block 1 by its face 2 in both cuts, so `Setup_Groups` finds the
  chain inconsistent and dissolves the group; each block's `darcy.txt` then sums to 5632 sweeps (plain cut) and 5636
  (reversed) instead of 13. The fields of the two cuts stay inside their bounds; the sweep count, which the deck fixes,
  catches it, in the plain cut already.
- the side-by-side sign taken as +1 (`w5` reversed along j): the fields stay inside their bounds; the last sweep's
  correction of each step (`darcy.txt` `dp_last`) moves by 0.35 of its scale against a bound of 2.0e-6, and the time of
  the last output by 4.4e-9 against 2.9e-11, and the test fails there. The record of the partner's second face entry
  then disagrees with the first one's offset, and `Setup_Groups` dissolves the group: a wrong sign gives no group, not a
  wrong one: a build that never forms such groups writes the same rows of `darcy.txt` on this cut (50 of 50), and on the
  plain cut the mutant writes the honest rows (50 of 50). On this deck the solve takes fewer sweeps without the
  side-by-side group, in both cuts. A build that never forms side-by-side groups passes this test, since both cuts run
  the same binary: the test pins that a reversal does not change the iteration's path, not that the groups exist. Their
  existence is pinned by the regression baseline (`test/baseline`), as it stands at this test: a build that never forms
  them moves 15 of its rows, in three cases (`ablation/periodic_receding`, `darcy/mass_balance_1d_2x`,
  `darcy/periodic_static`); that comparison is `test/run_regression.sh`, which ctest does not register. Every run takes
  hundreds of sweeps in every step and block: with the group 578 to 1059, 46658 in all (both cuts; with gfortran 13.3
  along j 46660), without it 503 to 1000, 43938 in all (the mutant along j; the build that never forms the group on both
  cuts and both compilers): the group's correction does not solve a step directly, it changes the path of the iteration,
  and so the sweep at which the tolerance is met and its correction (at step 7, 3.17e-4 of the reference pressure with
  the group, 1.90e-4 without). No row has a sweep count that the method fixes, so no count can pin this sign; the
  last-sweep column, 1.7e5 times its bound under the mutant, is its witness.

## The counts

The deck fixes the iterations of `skewed_3D` (1), `tensor_linear_2d` (9) and `sealed_profile` (13) and, in
`sealed_profile` and the transpiration deck, the single sweep of each step's directly solved group (1-D pressure lines
continued across the shared face: one group, whose lagged system one sweep solves exactly; the residual after it, in the
plain cut and the cut reversed along i, stays below 0.13 and 0.083 of the tolerance): every `darcy.txt` row must hold 1.
These are gated exactly in every run of those decks. The other counts are decided by a threshold and are printed, not
gated: the iterations of the skewed plate (2471) and the slab (642) by the residual threshold, the steps of `w5` (25)
and of the transpiration deck (3245) by the time reached with a step that the stability limit sets, the sweeps of the
pseudo-time solver (`tensor_linear_2d`) and of the line solver of `w5` by the solver's tolerance. A run whose iteration
count differs is compared on everything but `residual-history.dat` and `darcy.txt`, whose rows are its iterations.

## The planted defects

Each is refused on its own line of the test's output:

- the splitter: an axis that is not i, j or k; a block outside the cut; no axis; two `--reverse`; a `307` face in the
  reversed block; a pyrolysis outflow direction; a periodic face `201`. Nothing is written.
- the comparison, on copies of the outputs of the skewed plate, `sealed_profile` and `w5` (one defect each):
  - values: a value three bounds off (refused) and one 0.3 bound off (accepted); a gas velocity three absolute bounds
    off; a variable zero in the plain run and without a bound; one iteration fewer (printed, accepted);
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

Check lines without a planted defect: the iteration count of a `SOLUTIONTIME` that differs, a table's or a plain file's
differing tokens and an iteration log's differing row count, which fail only without bounds (the deck check's mode: a
deck holds no table, its files other than `bc.txt` and the Tecplot ones are compared byte for byte, and its
`SOLUTIONTIME` is a real number); of the arguments' refusal (the usage text) only the axis is planted, not two
`--bounds`, `--bounds` with `--deck` or a block that is not a number; the run's refusal of a rank without a block, under
`--mpi` (`owns_all.py`'s own refusals are planted in `run_mirror.sh`; this call could be planted only on two ranks, with
a stub solver writing a report in which one rank owns both blocks); the floor's refusals (a null draw that moved, a
variable whose kind differs between the compilers), since the floor is not a test. Not pinned either: a table by face
(`seb.txt`, `bc306-state.dat`) with no row in either run passes; the solver's refusal of a receding node whose periodic
image lies on a line of another length, beyond its tolerance (`Mod_Recession.f90`), has no demonstration.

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
