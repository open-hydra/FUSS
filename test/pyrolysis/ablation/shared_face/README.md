# The pyrolysis remap across the faces two blocks share

Gate `periodic_shared_face` of `run_physics_gates.sh`. It has no deck of its own: it stages
`../periodic_receding` twice and `make_jump.py` turns each copy into the gate's deck:

- block 1 at 300 K and block 2 at 600 K, every cell (`INPUT/ic.tec`);
- the kinetics frozen (`A = 0`, `INPUT/pyrolysis.dat`), `[FUSS-Darcy] quasi-steady = true`;
- the TEST ONLY `[FUSS-Ablation] sdot-override = 1.0e-5`, one step, its solution written.

The two blocks share a 101 face and a periodic pair (201); the jittered receding lines of this mesh make both sweep a
real volume. The first copy runs as it is. The second adds the TEST ONLY `[FUSS-MeshMotion] remap-no-reconstruction =
true`, which carries each cell's own vector through a shared face (the rule before the second-order remap): the pair audit must stop
it at step 1.

`verify.py HALO OWN OWN_EXIT_CODE [--base BASE]` checks:

- the first run's energy balance at step 1 (`E_tot + E_abl + Q_out - Q_src - E_tot(0)` within 1e-12 of `E_tot(0)`);
- the second run's stop, and the sum its message prints against the closed form
  `rho_v [h_v(300) S_1 + h_v(600) S_2]`, where `S_b` is block b's shared-face swept volume of the step;
- with `--base`, a run of the same deck on a binary from before the second-order remap: its energy balance misses that closed form.

Its docstring derives the tolerances.
