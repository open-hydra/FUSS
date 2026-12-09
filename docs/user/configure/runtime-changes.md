# Changes During a Run

FUSS reads `input.ini` again every `ini-diter` iterations (default 10000). Keys used during the iterations take effect from then on: for example `vnn`, `res-threshold`, `time-threshold`, `iter-threshold`, `level<m>-iter` and the output frequencies.

- IRS cannot be switched on at runtime: `irs-beta > 0` in a run started without it is ignored with a warning. `irs-beta = 0` switches it off (see [Implicit Residual Smoothing](../../theory/numerics/time/residual-smoothing.md)).
- The values read at runtime must keep to the rules of the registry, as at set-up.

`ini-error` in `[FUSS-IO]` decides what an error in a runtime reading does:

| `ini-error` | Effect |
|---|---|
| `warn` (default) | The whole reading is discarded, including its valid keys. One warning gives the iteration and the error (`Input file, read again NOT TAKEN`); the run goes on with its previous values. |
| `stop` | Every rank stops with the message and exit code 1, as at set-up. |
