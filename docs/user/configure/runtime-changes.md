# Changes During a Run

FUSS reads `input.ini` again every `ini-diter` iterations (default 10000); every rank reads the text
that rank 0 passes, so every rank takes the same decision. A reading without error changes only the
runtime-mutable keys (`res-threshold`, `time-threshold`, `iter-threshold`, `sol-diter`, `sol-dtime`,
`res-diter`, `shell-diter`, `ini-diter`, `atomic-output`: `RUNTIME_MUTABLE` in `src/lib/config/Backend_INI.f90`). Any
other changed key keeps its set-up value and is listed in `OUTPUT/<prefix>runtime-ini-ignored.txt`,
`vnn`, `level<m>-iter`, `irs-beta` and the multigrid keys among them. A runtime-mutable key taken out of
`input.ini` during the run keeps the value in force: it does not go back to its default.

- IRS can be neither switched on nor off during a run (see [Implicit Residual Smoothing](../../theory/numerics/time/residual-smoothing.md)).
- The values read at runtime must keep to the rules of the registry, as at set-up.
- With MPI, rank 0 alone reads `input.ini` and passes its text to every rank, at set-up and at every reading during the run (see [Parallel Execution](../parallel.md)); only rank 0 writes `OUTPUT/runtime-ini-ignored.txt`.

`ini-error` in `[FUSS-IO]` decides what an error in a runtime reading does:

| `ini-error` | Effect |
|---|---|
| `warn` (default) | The whole reading is discarded, including its valid keys. One warning gives the iteration and the error (`Input file, read again NOT TAKEN`); the run goes on with its previous values, and `OUTPUT/<prefix>runtime-ini-ignored.txt` gets the line `reading not taken: <error>`. |
| `stop` | Every rank stops with the message and exit code 1, as at set-up. |

An error of the reading is a file that cannot be read, or a value out of its rule, that does not read
as its type or that is not finite. The value of `ini-error` in force when the reading starts decides.
