# Changelog

All notable changes to FUSS are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and FUSS numbers its releases by
[Semantic Versioning](docs/development/versioning.md). An entry that begins with **Breaking.** asks a user to change an
input or a build.

## [Unreleased]

### Changed

- A run that cannot write its solution three times in a row (disk full, quota, permission) stops, every MPI rank together,
  with exit code 1 and the message `3 solution outputs in a row were not written`: it went on to its end, and could compute
  for days and save nothing. One or two failed outputs are a warning, as before, and one that is written starts the count
  again. The solution files written at one iteration are one output; the walls and the diagnostic do not count. See
  [Output](docs/user/configure/output.md#when-the-disk-is-full).

### Fixed

- A row of `residual-history.dat` or a probe file that cannot be written (disk full, quota) is lost with a
  warning, the file keeps whole rows only and the run goes on; the number of the rows lost is printed when a row is written
  again and at the end. Built with ifx the run stopped; built with gfortran nothing was said, and the file could be left with
  NUL characters in place of rows.

## [1.3.0] - 2026-12-28

### Added

- `atomic-output` in `[FUSS-IO]` (`true`, `nosync`, `false`; default `true`): the field, wall and diagnostic outputs
  replace the previous files only with complete ones. Each is written under a temporary name (`field.part.tec`), forced
  to the disk and renamed over the old file (ORION's `Lib_AtomicFile`); a vtk output takes in turn two sets of block
  files, `vtk/fieldBlock1.vts` and `vtk/fieldBlock1.b.vts`. `nosync` skips the sync, `false` writes in place as before.
  Without the key, a run takes `FUSS_atomic_default`, which a program that runs FUSS (hydra) sets before the set-up. See
  [Output](docs/user/configure/output.md#files-written-whole).

### Changed

- A field, wall or diagnostic output that cannot be written prints `[WARNING] <file> was not written (status <n>)`, as
  ARES does, and the run goes on with the previous file; before, the failure went unreported. The temporary files that
  a run stopped during a write left are deleted at the start and at the normal end of every run.
- ORION is required from release 2.3.0 on, whose writers replace a file only with a complete one (`Lib_AtomicFile`).

## [1.2.0] - 2026-12-11

### Added

- The parts of the FAS cycle are public (`FAS_Smooth`, `FAS_Restrict`, `FAS_Forcing`, `FAS_Correct`, `FAS_Cycle_End`
  in `Mod_FAS.f90`; `FAS_Level` is made of them, its results unchanged), so that hydra-AF and hydra-MF drive FUSS's
  levels with ARES's or MOSE's in one cycle (`[HYDRA-Multigrid] cycle`, flag `HYDRA_FAS`): FUSS then allocates the
  arrays of the cycle and stops at set-up with `integration-variables = prim`, `levels = 1` or a time-accurate run.
  See [Multigrid and FAS](docs/user/advanced/multigrid.md#under-the-hydra-coupling).

### Fixed

- Multigrid: `level1-iter` left out (or 0) ran the finest level for one iteration, and under the hydra coupling
  reported the end of the run at every step, so FUSS's postprocess (residual history, outputs) was skipped. The finest
  level now runs to `iter-threshold`, as a run with one level, as in ARES. The warning on `iter-threshold` with
  `levels > 1` is given only when `level1-iter` is set.
- The shell line names the grid level (`FUSS Grid Level n | ...`) only when the run solves a coarser level of the
  grid sequence, as in ARES and MOSE; a run on the finest level (one that starts there, as under a hydra-AF cycle
  restarted on level 1) prints `FUSS | Iter = ...`. Before, every run with `levels > 1` printed the level.

## [1.1.1] - 2026-12-09

### Changed

- Documentation: the User and Theoretical Guides follow MOSE's layout; the link anchors are checked.
- Multigrid: the V&V study is split into four pages; the method and its limits are in the Theoretical Guide,
  the keys and the advice in a new User Guide page, [Multigrid and FAS](docs/user/advanced/multigrid.md).
- `bin/DocGen` writes the registry to `docs/user/reference/registry.md`.
- The stage-by-stage step is documented in [Using FUSS as a Library](docs/development/library.md).
- `CITATION.cff`: version 1.1.1 and its authors.

## [1.1.0] - 2026-12-04

### Added

- `Shared_Step_Begin`, `_Stage`, `_End`: a coupler takes a time-accurate step stage by stage, between another
  solver's stages; the test `SharedStep` holds it to `Explicit_Step`, bit for bit.
- Periodic faces, BC `201`: a block connection through the rigid motion of the pair of faces, fitted at set-up.
  See [Periodic Faces](docs/user/boundaries/periodic.md).

## [1.0.0] - 2026-11-16

### Changed

- **Breaking.** `vnn` follows MOSE's convention, without FUSS's factor 2: halve every `vnn` of a deck to keep its
  step. The limits are 0.5 (euler, RK2) and 0.628 (RK3); the default is 0.15.
- **Breaking.** `res-threshold` is relative to the first residual of each grid level, as in MOSE; a time-accurate run
  no longer ends on it.
- **Breaking.** An update that leaves the property table or is not finite stops the run, also with IRS.
- Block connections carry one flux per face: a mesh split into blocks gives the fluxes of the unsplit mesh.
- A face between two materials takes the series conductivity of its half cells; so does the time step.
- The cell volume is the exact one of the trilinear cell; results change in the last bits.
- The residual is summed in a fixed order: results do not depend on the number of threads or ranks.
- MPI runs in `FUNNELED` mode with fixed tags; every error stops every rank with exit code 1.
- Text outputs write 17 significant digits; steady solutions carry minus the iteration count as their time.
- ORION is a release checked out by the configure (`lib/ORION`, `deps.lock`); FiNeR is the submodule `lib/FiNeR`.
- The documentation is built with Zensical; each test folder's README gives its setup and run commands.

### Added

- `diffusive-metric` (`stencil`, default, or `mean`): the stencil metric is exact for linear fields on any mesh.
- `ini-error` (`warn` or `stop`): what an error in a runtime reading of `input.ini` does.
- `decomposition-map`: the MPI rank of every block from a file.
- Exact restart: every solution stores the run counters and the first residual, in every format.
- Set-up checks with exit code 1 on every rank: `input.ini`, `bc.txt`, property tables, degenerate or folded cells.
- The log prints the mesh type and the largest skew factor of the time step.
- CTest tiers (`fast`, `validation`, `verification`, `smoke`, `needs-mpi`), 20 new tests, and GitHub CI.
- `USE_IPO` (default ON, `install.sh --no-ipo`): interprocedural optimization of the RELEASE build.
- Versioning: ORION 2.1 or a later 2.x, FiNeR v2.3.0; a library off its requirement stops the configure.
  See [Versioning](docs/development/versioning.md).

### Removed

- The submodules `lib/ORION` and `lib/third_party/*`; `ORION_PATH`, `FINER_PATH`, `FINER_DEPS_PATH`;
  `install.sh update`.

### Fixed

- A 3-D mesh whose block 1 is one cell thick ran as 2-D.
- The time step of cells skewed in all three directions exceeded the stability limit by up to 1/8.
- Wall boundary conditions on skewed meshes; BC 303 dropped `qrad`; the `prim` update with variable `c_p`.
- The wall output matches the applied flux, so a converged run closes its energy balance.
- Chimera corner ghosts (a data race) and the ghosts at the ends of chimera faces.
- Restart from `.szplt`, multigrid restarts, probe rows after a restart, `st.*` read with `ic-format`.
- VTK wall output of multigrid runs.
- The MPI build with gfortran 10 or later; the gfortran RELEASE build with IPO.

## [0.1.0] - 2026-05-26

First public release.

[Unreleased]: https://github.com/open-hydra/FUSS/compare/v1.3.0...HEAD
[1.3.0]: https://github.com/open-hydra/FUSS/compare/v1.2.0...v1.3.0
[1.2.0]: https://github.com/open-hydra/FUSS/compare/v1.1.1...v1.2.0
[1.1.1]: https://github.com/open-hydra/FUSS/compare/v1.1.0...v1.1.1
[1.1.0]: https://github.com/open-hydra/FUSS/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/open-hydra/FUSS/compare/v.0.1.0...v1.0.0
[0.1.0]: https://github.com/open-hydra/FUSS/releases/tag/v.0.1.0
