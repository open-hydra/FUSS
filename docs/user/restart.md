# Restart

Set `newrun = false` in `[FUSS-Parameters]`: FUSS restarts from `OUTPUT/field.*` (or, when it is missing, from the last `OUTPUT/field<n>.*`) in `sol-format`. The thresholds (`res-threshold`, `time-threshold`, `iter-threshold`) can be changed before restarting. What is read back is described [below](#restarting-from-a-solution): a run split in two and restarted writes the files of the run in one go.

---

## Restarting from a solution

With `newrun = false` FUSS reads `OUTPUT/field.*` in `sol-format`, or, when it is missing, the last
of `OUTPUT/field1.*`, `field2.*`, .... A run split in two and restarted writes the files of the run
in one go, byte for byte, in every format, with probes, time-based outputs, multigrid and FAS cycles.

**What is read.**

- The grid, `T` and `matID` come from the solution file.
- $\dot q_\text{vol}$ is read again from `INPUT/st.*`, so it can be changed between runs. It is an
  input file: its extension follows `ic-format`, whatever `sol-format` is.
- The restart counters stored with the solution (see [Output](configure/output.md)): the global and
  fine-level iteration counts, the number of the last numbered output, the time of the last
  time-based output, the grid level, and the first residual (the unit of `res-threshold`).

**Kind of run.** A solution with a negative time comes from a steady run (the writers stamp it with
minus the global iteration count); otherwise it is time-accurate.

- A time-accurate run continues from the solution time.
- A time-accurate run restarted from a steady solution starts at $t = 0$ with new counters.
- A steady run restarted from a time-accurate solution counts its iterations from the integer part
  of the time.
- A solution without a time, or with a time or counter that is not finite, stops the run at set-up.
  Use such a file as `INPUT/ic.*` with `newrun = true`.

**Stops and outputs.**

- `time-threshold` is the simulated time; `iter-threshold` and `level<m>-iter` count the iterations
  of the restarted run only.
- `residual-history.dat` and the probe files are appended to. Rows written after the solution read
  are dropped first.
- On a restart from an older numbered solution, `energy-budget.txt`, `seb.txt`, `interface-flux.txt` and `darcy.txt` keep the previous run's rows past that solution; the residual history and the probe files are cut there.
- With `sol-overwrite = false` the numbering continues from the stored output number, and earlier
  snapshots are kept.
- With multigrid, a solution written at level 1 goes on at level 1: the coarse levels are restricted
  from it.
- Under FAS cycles a run that reaches `level1-iter` inside a cycle ends at the end of that cycle, so
  a split always falls on a cycle boundary.

**A solution without the counters** (written by the other kind of run) restores `T`, the time and,
for a steady run, the iteration count. The counters then start as in a new run: multigrid starts
from the coarsest level, numbered outputs continue after the last `field<n>.*` found in `OUTPUT/`,
and `res-threshold` is measured from the first iteration of the restart, with a warning. To stop
about where the uninterrupted run would, divide `res-threshold` by the ratio of the restart residual
to the first one of the history.

**Limits.**

- With `res-diter > 1` the first iteration of a restart computes a fresh residual, so an end on
  `res-threshold` can come up to `res-diter` iterations earlier than in the uninterrupted run.
- With `vnn-rise-threshold > 0` and FAS cycles, the ramp counters of the coarse levels are not
  stored.
