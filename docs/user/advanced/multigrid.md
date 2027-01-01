# Multigrid and FAS

Multigrid speeds up steady runs. FUSS builds coarser copies of the mesh: with `cycle = none` it uses them once, to give
the fine grid a first guess (grid sequencing); with `cycle = v` or `w` it uses them at every step, to remove the smooth
part of the error (FAS cycles). How both work is in the Theoretical Guide: [Multigrid](../../theory/numerics/time/multigrid/index.md)
and [The FAS Cycle](../../theory/numerics/time/multigrid/fas-cycle.md).

## Setting it up

```ini
[FUSS-Multigrid]
levels      = 3        ; number of grid levels (1: no multigrid)
level1-iter = 20000    ; iterations of the finest level
level2-iter = 1        ; one iteration per coarse level: descend at once
level3-iter = 1
cycle       = w        ; none (grid sequencing), v or w
pre-iter    = 2
post-iter   = 1
coarse-iter = 10
```

| Key | Default | What it does |
|---|---|---|
| `levels` | 1 | the number of grids; every block's cell counts must divide by $2^{\text{levels}-1}$, with at least 2 cells per direction on the coarsest |
| `level<m>-iter` | 0 | the iterations of level $m$ (1 the finest); 0: `iter-threshold` on level 1, one iteration on a coarse level |
| `cycle` | `none` | `none`, `v` or `w` |
| `pre-iter`, `post-iter` | 2, 1 | the smoothing iterations of a level before and after its coarse-grid visit |
| `coarse-iter` | 10 | the iterations on the coarsest level of a cycle |
| `prolongated-diter` | 0 | coarse levels: the least iterations between two writes of the prolongated fields |

`levels` is not in the [parameter registry](../reference/registry.md): FUSS reads it first, to know how many
`level<m>-iter` keys to expect.

**When the levels stop.** Level $m$ runs `level<m>-iter` iterations, or until its residual has fallen by
`res-threshold` from its first iteration. The finest level ends at `level1-iter`, `res-threshold` or
`time-threshold`. Without `level1-iter` (or with `level1-iter = 0`) it runs to `iter-threshold`, as a run with one
level; with `level1-iter` set, `iter-threshold` is not used, and set-up warns when it is given.

**The shell line.** It names the grid level (`FUSS Grid Level n | Iter = ...`) only when the run solves a coarser
level of the grid sequence: it starts on a coarse level and some coarse `level<m>-iter` is above 0. With every coarse
`level<m>-iter` at 0, or a run that starts on the finest level (a restart, or a cycle whose coarse levels only serve
the cycle), the line is that of one grid (`FUSS | Iter = ...`), as in ARES and MOSE. The choice is made at the first
line and kept to the end of the run.

## What the cycles need

Set-up stops a cycle request (`cycle = v` or `w`) with:

- `levels = 1`;
- `time-accurate = true`: the cycles are for steady runs;
- `integration-variables = prim`;
- `pre-iter + post-iter = 0`.

## Under the hydra coupling

With `[HYDRA-Multigrid] levels` above 1, FUSS takes `level<m>-iter` and `prolongated-diter` from `[HYDRA-Multigrid]`;
the cycle keys of `[FUSS-Multigrid]` are not read. The cycle is then hydra's (`[HYDRA-Multigrid] cycle = v` or `w`, in
hydra-AF and hydra-MF): FUSS's coarse levels are smoothed together with those of the gas solver (ARES or MOSE), the
coupled walls set on every level from both solvers' state, through FUSS's own transfers and forcing terms. It needs
`integration-variables = cons` (set-up stops with `prim`), and the fine-level counter advances by one per coupling
step. See [hydra's input guide](https://open-hydra.github.io/hydra/user/input/#hydra-multigrid).

With `[HYDRA-Multigrid] levels = 1` (or no section), FUSS reads its own `[FUSS-Multigrid]`, and its own cycle sees the
coupled walls on the finest level only: on the coarse levels they are adiabatic. A solid whose other faces are
adiabatic or symmetric has then nothing on its coarse levels that fixes its temperature level, and the cycle can
diverge: use hydra's coupled cycle for a conjugate case.

## Changes during a run

`iter-threshold` (without multigrid) is re-read with `input.ini`: lowering it to or below the iterations already
done ends the run at the next reading. `level<m>-iter`, `prolongated-diter` and the cycle keys (`cycle`, `pre-iter`,
`post-iter`, `coarse-iter`) keep their set-up values: none of them is a key a reading of `input.ini` may change (see
[Changes During a Run](../configure/runtime-changes.md)), and a changed value is listed in
`OUTPUT/<prefix>runtime-ini-ignored.txt`.

## Counters and output

- **Iterations.** Under cycles the fine-level iteration counter advances by `pre-iter + post-iter` per step.
- **Intervals.** `res-diter`, `shell-diter` and `sol-diter` are tested at the end of each cycle only, so an interval
  that is not a multiple of the per-cycle count stretches. With the defaults the residual history gets one entry per
  cycle.
- **The end of a run.** A run that reaches `level1-iter` inside a cycle finishes that cycle and ends on its boundary,
  the state a restart goes on from. `res-threshold` and `time-threshold` end the run at once.
- **Coarse levels.** Every field write of a coarse level also writes its solution prolongated to the finest level
  (`field-prolongated`, `wall-prolongated`). On a large mesh that write can cost more than the coarse iterations
  between two writes: `prolongated-diter` (its set-up value) spaces it out. The end of a level always writes it.

## Restart

A restart reads a solution written at level 1 and goes on at level 1: the coarse levels are restricted from it. A
solution without the restart counters starts again from the coarsest level (see
[Restart](../restart.md#restarting-from-a-solution)).

## Choosing the settings

From the [measurements](../../vv/fas/index.md):

- **Default choice: `cycle = w` with IRS** (`irs-beta = 0.5`, `vnn = 1.0`). It needs the fewest iterations on most
  cases, converges at a rate independent of the mesh, ignores `coarse-iter` on deep hierarchies, and is safe with
  chimera at any depth.
- **Wall time is not iterations.** W + IRS costs more per fine iteration than V or W alone. Where the cycles end within
  a few hundred iterations of each other, the cheapest cycle wins the clock. For a case that runs many times, time the
  candidates on it.
- **Descend at once** (`level<m>-iter = 1` for m > 1): cycling from the start beats long sequencing stints.
- **`coarse-iter = 10`** (the default) suits deep hierarchies. Raise it only on two levels, where the coarse solve
  sets the rate.
- **V without IRS:** at most three levels, unless tested on the case.
- **Strongly anisotropic cells:** the cycles do not pay; use the single grid, or IRS alone.
- **Material jumps inside a block** need no special setting.

The run reports halved or dropped updates (`FAS: ...`). A few during a transient are harmless; a steady stream means
the cycle is not converging: switch to W, or add IRS.
