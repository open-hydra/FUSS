# Output and Probes

| File | Content |
|------|---------|
| `field.*` | Cell values: `T`, `matID`, `qvol`, `k`, `rho`, `cs` ($c_p$), `h` |
| `field<n>.*` | Numbered snapshots, with `sol-overwrite = false` |
| `wall.*` | Wall faces (codes 301–305): wall temperature `Tw` and heat flux into the solid `qw`; written when `bc.txt` has walls |
| `diagnostic.*` | Steady runs: cell residual `E` and local time step `dt` |
| `residual-history.dat` | Iteration, time, residual (every `res-diter` iterations) |
| `<probe>.txt` | Probe time histories |
| `field-level<n>.*`, `wall-level<n>.*` | Multigrid: solution and wall data of coarse level `<n>`, written while it is computed and when the run moves to the next finer level |
| `field-prolongated.*`, `wall-prolongated.*` | Multigrid: the coarse solution prolongated to the finest level, written with the coarse-level output (see `prolongated-diter`) |

- **The final solution is always written to `field.*`.** A numbered solution due at the last iteration is written before it, so a run that ends on an output iteration leaves the same files as one that goes on.
- **Solution time.** The field and wall files carry the physical time of a time-accurate run, or minus the global iteration count of a steady one (a negative `SOLUTIONTIME` in Tecplot, the `TIME` field data in VTK).
- **Restart counters.** Every field file also stores what a restart needs: `CYCLE` (the global iteration count), `FUSS_ITERATION`, `FUSS_OUTPUT_NUMBER`, `FUSS_GRID_LEVEL`, `FUSS_LAST_OUTPUT_TIME` and `FUSS_RES_REFERENCE` (the first residual, the unit of `res-threshold`). In a Tecplot ASCII file they are six `DATASETAUXDATA` lines after the last zone: a script that reads a `.tec` file must stop at the first line that is not a number.
- **Exact restart.** The text formats write every real with 17 significant digits and `.szplt` stores 64-bit values, so a restart reproduces the field exactly in every format (see [Restart](../restart.md#restarting-from-a-solution)).
- The `.vtm` file lists its block files relative to its own folder (`vtk/fieldBlock1.vts`, or `vtk/fieldBlock1.b.vts`: see [Files written whole](#files-written-whole)).

## Files written whole

`atomic-output` in `[FUSS-IO]` says how an output replaces the previous one (a reading of `input.ini` during the run takes a new value):

| Value | Write |
|-------|-------|
| `true` (default) | under a temporary name, `field.part.tec` for `field.tec`, forced to the disk, renamed over the previous file |
| `nosync` | the same, without forcing the file to the disk before the rename |
| `false` | in place, as earlier versions of FUSS did |

With `true`, a reader, a copy taken during the write, a run stopped during it (a time limit, `kill -9`), a full disk or a crash of the machine leave the previous complete file or the new complete one, never a file written in part. `nosync` saves the sync, a wait for the disk at each output file, which is large on rotational disks and can be long on a network file system: a crash of the machine before the system has written the data may then leave the new name on an empty or short file. `false` needs no room for a second copy, and a write that is interrupted leaves a broken file.

A vtk output takes in turn two sets of block files, `vtk/fieldBlock1.vts`, ... and `vtk/fieldBlock1.b.vts`, ...: each output writes the set that `field.vtm` does not list, puts the new `field.vtm` in the place of the old one, and deletes the block files that only the old one listed. A viewer that holds the old `.vtm` open loses its block files: reload it. With `false` the set that `field.vtm` lists is written over.

An output that cannot be written (disk full, quota, permission) leaves the previous file and prints `[WARNING] <file> was not written (status <n>): disk full, quota or permission?`, `<file>` the file the output writes (`OUTPUT/field.tec`, `OUTPUT/wall.vtm`, ...); the run goes on. A run stopped during a write leaves its temporary file, which no reader takes for an output: FUSS deletes the temporary files of its outputs (the names `field*`, `wall*`, `diagnostic*` and `bc306-state*` of `OUTPUT/`, after the phase prefix, with `.part` before their extension) at the start and at the normal end of every run.

The restart state of the ablating walls, `OUTPUT/bc306-state.dat`, rewritten at every output, follows the same rule (`bc306-state.part.dat` while it is written): with `true` or `nosync` a write that does not end leaves the previous state for a restart. A state file that cannot be opened or renamed stops the run with `[ERROR] ablating wall: ...`.

### When the disk is full

- **A solution that cannot be written** is a warning and the run goes on: the solution is still in memory, and the next output may find space. The third solution output in a row that is not written stops the run with exit code 1, every MPI rank together. The solution files written at one iteration are one output; the walls and the diagnostic do not count, and the output at the end of a run stops nothing.
- **A row of `residual-history.dat` or a probe file that cannot be written** is lost with a warning, and the run goes on. The file keeps whole rows only. FUSS prints how many rows were lost when it writes the next one, and at the end of the run.

With ORION 2.3.0 and gfortran, a text Tecplot or a vtk file cut by a full disk can pass for a whole one: it is then neither a warning nor counted. A run built with ifx stops when the file that takes its standard output is on the full disk.

A program that runs FUSS, such as hydra, gives the value that a run takes when `[FUSS-IO]` does not hold `atomic-output` (`FUSS_atomic_default`, `true` when FUSS runs alone).

## Formats

`sol-format` (output and restart) and `ic-format` (initial condition) in `[FUSS-IO]`:

| Value | Files |
|-------|-------|
| `tecplot ascii` | Tecplot ASCII, `.tec` (default) |
| `tecplot binary` | Tecplot binary, `.szplt` (needs TecIO: refused at setup, for `sol-format` and `ic-format`, when FUSS is built with `USE_TECIO = false`) |
| `vtk ascii` | VTK ASCII: `field.vtm`, block files under `OUTPUT/vtk/` |
| `vtk binary` | VTK base64, same layout |
| `vtk raw` | VTK raw appended binary, same layout |

## Frequency

| Key in `[FUSS-IO]` | Meaning |
|--------------------|---------|
| `sol-diter` | Write the solution every N iterations |
| `sol-dtime` | Write the solution every N seconds of simulated time |
| `sol-overwrite` | `true`: overwrite `field.*`; `false`: write `field1.*`, `field2.*`, ... |

---

## Solution Output

- **Steady runs**: with `sol-overwrite = true` one field file is written every `sol-diter`
  iterations, overwriting the previous one.
- **Transient runs**: with `sol-overwrite = false` a numbered file (`field1.tec`, `field2.tec`, …) is
  written every `sol-diter` iterations or `sol-dtime` seconds.
- **Probes**: the temperature at a cell, every `dtime` seconds, independent of the field writes. See
  [Probes](#probes).

## Probes

```ini
[FUSS-Probes]
probe1 = p1
probe2 = p2

[p1]
index-position = 1 90 1 1
variables = T
dtime = 1.0e-1
```

| Key | Meaning |
|-----|---------|
| `index-position` | `block i j k` of the probe cell |
| `position` | `x y z`, used when `index-position` is not given: the probe takes the cell with the nearest centre |
| `variables` | Recorded variables: `T`, and `p_pg` (the gas pressure) under the type-2 gas closure; another name stops the run at set-up |
| `dtime` | Write at the multiples of `dtime` seconds of simulated time (at most once per step, from the first multiple after the start or restart time) |
| `diter` | Write every `diter` iterations |

Each probe writes `OUTPUT/<name>.txt` (`OUTPUT/p1.txt` above): one line per record, the time (or the iteration, for `diter`) followed by the variables.

- A new run replaces the probe files. A restart appends to them, creates any that are missing, and first drops the rows written after the solution it restarts from.
- The time-based rows fall on the multiples of `dtime`, so a restarted run writes the rows of the uninterrupted one.
- Every row is flushed when written: a killed run keeps every row it wrote. The same holds for `residual-history.dat`.
- A probe name has at most 16 characters: a longer one is refused at setup, as is any string value longer than the variable that holds it.

---
