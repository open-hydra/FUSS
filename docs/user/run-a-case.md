# Run a Case

A FUSS case is a directory holding `input.ini` (the solver settings) and `INPUT/` (mesh, initial state, materials, boundary conditions). FUSS runs in that directory and writes its results to `OUTPUT/`.

FUSS reads only its own sections of `input.ini`, `[FUSS-*]` and the probe sections (see [Input File](input.md)). The other sections in the test cases (`[GRIB-*]`, `[GPB-*]`, `[ICB-*]`, `[STB-*]`, `[BCB-*]`, the named BC sections) are the input of two pre-processors of hydra, which are not part of FUSS:

- **GRIB** builds a structured multi-block mesh from `[GRIB-meshgen]` and `[GRIB-Block<n>]`.
- **ATLAS** writes the `INPUT/` files from the mesh and the other sections: `phase.txt` and `properties.dat` (GPB), `ic.tec` (ICB), `st.tec` (STB), `bc.txt` (BCB). ATLAS puts them in `fromATLAStoSolver/`; FUSS reads them from `INPUT/`.

Any script can write these files instead; `test/steady-state/skewed_Plate/make_inputs.py` does so for its case. The formats are given in [Materials](materials.md), [Initial Conditions](initial-conditions.md) and [Boundary Conditions](boundary-conditions.md).

---

## Running the Solver

Run FUSS from the case directory:

```bash
mkdir -p OUTPUT
ulimit -s unlimited
export OMP_NUM_THREADS=4
/path/to/FUSS/bin/FUSS
```

FUSS does not create `OUTPUT/`. It may need a large stack: `ulimit -s unlimited`, and `export KMP_STACKSIZE=100M` with the Intel runtime.

The test cases carry `FUSS.sh`; its options go before the task:

```bash
./FUSS.sh solve                  # 1 process, 1 thread
./FUSS.sh -p 4 solve             # 4 OpenMP threads
./FUSS.sh -m 2 solve             # 2 MPI ranks
./FUSS.sh -m 2 -p 10 solve       # 2 ranks x 10 threads
./FUSS.sh -b solve               # in the background: output to logfile and errors_file, PID in .ID
./FUSS.sh kill                   # stop the background run
```

`solve` creates `OUTPUT/` and `bin/`, sets the stack limits and `OMP_NUM_THREADS`, copies the repository's `bin/FUSS` to `./bin/FUSS` when it is newer, and runs it (through `mpirun` with `-m`). The repository is found through `MASTERDIR=../../..`, the depth of the test cases: change it for a case elsewhere. Threads, ranks and the block partition are described in [Parallel Execution](parallel.md).

---

## Exit Codes

A run that ends well has exit code 0. **Every error ends the run with exit code 1**, after writing the message and flushing the output.

- The line `[RANK r] STOP: <message>` (`STOP: <message>` in a serial build) names the stop. An `[ERROR]` line above it says where: the file and line, or the key and value.
- With MPI every rank stops together.
- A run that stops at set-up writes no solution.

Errors are checked in the input file, the material tables, `bc.txt`, the time tables, the initial condition or restart solution, the probes, the multigrid and FAS settings, and the decomposition map. During the run, a temperature that is NaN or outside the property table stops the run on the rank that finds it; the launcher ends the others.

---
