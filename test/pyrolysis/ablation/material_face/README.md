# The pyrolysis remap across a face between two materials

Gate `material_face` of `run_physics_gates.sh`. It has no deck of its own: it stages `../periodic_receding` (two blocks
of a 60 degree sector, 6 x 3 x 4 cells each, joined by a 101 face and a periodic pair 201, both receding) and
`generate.py` turns the copy into the gate's deck:

- a second material TACOT2, TACOT row for row in every table, in `pyrolysis.dat` and `phase.txt`, the material of
  block 2 (the two materials differ only by their name and their sub-phase slots);
- block 1 at 300 K; block 2 at 450 K in its cells next to the shared faces (j = 1 and 3) and 600 K at j = 2;
- the kinetics frozen (`A = 0`), `[FUSS-Darcy] quasi-steady = true`, the TEST ONLY `[FUSS-Ablation] sdot-override =
  1.0e-5`, one step, its solution written.

The rule it pins. Where the cell next to a shared face and the partner's first cell hold two materials, the pyrolysis
remap takes the face as any other block face, whether or not the partner recedes: the reconstruction of the cell next
to it along the face normal has a zero slope (first order in that cell), and each side's sweep of the face carries
that side's own state. The remap carries nothing through the face from one block to the other, so it does not
conserve mass and energy across it where it sweeps a volume (conduction and the gas flow still pass through it); the
set-up prints one NOTICE per pair of receding blocks, each of one material, that share such a face (a block that
holds several materials gets the rule without the notice), and the pair audit leaves the face out. (A donor's
sub-phase masses fill the slots of its own material, which a cell of another material does not read.)

`verify.py RUN` checks, each on its own line:

- (notice) one NOTICE line naming blocks 1 and 2, TACOT and TACOT2;
- (chi) every chi of every cell stays 0 to the remap's round-off: only the remap moves chi here, and a cell that gains
  volume through the face must receive its own material's masses;
- (closure) the step-1 energy closure `E_tot + E_abl + Q_out - Q_src - E_tot(0)` equals the energy the two sides of the
  shared faces create, `rho_v [h_v(300) S_1 + h_v(450) S_2]`, with `S_b` block b's swept volume of the step through its
  shared faces (from `MESH/mesh.tec` and the step's nodes, by the helpers of `../shared_face/verify.py`). Block 2's
  cells next to the faces lie between 300 and 600 K, so a reconstruction that read block 1's cells there would carry
  another value and miss the closed form.

Its docstring derives both tolerances. On the remap before this rule the three lines fail: no notice, chi of order
1e-5 in the cells that gain volume through the faces, the closure off by the closed form itself.
