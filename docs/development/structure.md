# Code Structure

This page describes the repository layout, the modules of the FUSS library and the order in which the solver calls them.

---

## Repository layout

```
FUSS/
├── CMakeLists.txt        # top-level build: ORION, FiNeR, src/lib, src/app, test
├── install.sh            # build / compile / update
├── mkdocs.yml            # documentation site
├── cmake/                # compiler flags, OpenMP/MPI detection, the libraries and their checks
├── src/
│   ├── app/
│   │   ├── main.f90      # solver executable (bin/FUSS)
│   │   └── docgen.f90    # writes docs/user/reference/registry.md (bin/DocGen)
│   └── lib/              # FUSS library (FUSSL), see below
├── lib/
│   ├── MORPH/            # submodule: mesh motion (FUSS links its library MORPHL)
│   ├── ORION/            # a release checked out by the configuration (not tracked): Tecplot/VTK I/O, bundles TecIO
│   └── FiNeR/            # submodule at v2.3.0: INI parser; its libraries are cloned into src/third_party/
├── test/
│   ├── CMakeLists.txt    # CTest definitions
│   ├── run_case.sh       # runs one case for CTest
│   ├── steady-state/     # verification cases
│   ├── transient/        # verification cases
│   └── numerics-features/# chimera, residual convergence, parallel timing
└── docs/                 # documentation sources (Zensical, mkdocs.yml)
```

`bin/`, `build/` and `CMakePresets.json` are created by the build and ignored by git.

---

## Library sources

| Directory | Files | Content |
|-----------|-------|---------|
| `base/` | `Parameters_m`, `Global_m`, `Base_Types_m`, `Advanced_Types_m`, `Series_Data_m`, `Finite_m`, `Hook_Interface_m`, `Field_List_m` | Constants, ghost layers `gc` and dimensions `ndir`, block/domain/BC types, time tables of BCs 301/302, test of a value for NaN and infinities (`Not_Finite`); the checked interface of the per-stage user hook (`external_function_if`); the one list of per-cell fields the pyrolysis and Darcy rows add (allocation, restart, output, halo exchange) |
| `config/` | `Config_Types_m`, `Registry`, `Backend_INI`, `Read_Ini`, `Register_Sim_Param`, `Register_IO`, `Register_Numerics`, `Register_Pyrolysis`, `Register_Darcy`, `Register_Ablation`, `Assign_Setup` | Settings objects (`obj_*`), `input.ini` key registry and reader, scheme selection; the `[FUSS-Pyrolysis]`, `[FUSS-Darcy]` and `[FUSS-Ablation]` registries |
| `driver/` | `Procedures_m`, `Wrap_Setup`, `Wrap_Solve`, `Wrap_Postprocess`, `Mod_Allocate_Data` | `FUSS_type` with `setup`, `solve`, `postprocess`; allocation |
| `io/` | `Load_Table`, `Load_Pyrolysis`, `IO_Solution`, `IO_BC`, `IO_Wall`, `IO_Probes`, `IO_Rows` | Property tables, initial condition and solution files, `bc.txt`, wall output, probes; the pyrolysis material files (`pyrolysis.dat`, `virgin.dat`, `char.dat`, `gas.dat`) |
| `numerics/fluxes/` | `Mod_Fluxes`, `Lib_Diffusive`, `Lib_Diffusive_Tensor` | Interior diffusive fluxes; the face kernel of the Darcy pressure equation and its gas-enthalpy flux |
| `numerics/fluxes/bc/` | `Mod_BC_Fluxes`, `Lib_BC_Fluxes`, `Lib_BC_Fluxes_Connection`, `Lib_BC_Fluxes_Wall`, `Lib_BC_Fluxes_Wall_Ablating` | Boundary fluxes: dispatch, face helpers, block connection and chimera (101, 102), walls (301–305), the ablating wall (306, 307) |
| `numerics/space/` | `Mod_Metrics`, `Lib_Metrics`, `Lib_Stencil_Metrics`, `Lib_Ghost`, `Lib_Periodic`, `Mod_Periodic_Checks`, `Mod_Recession` | Metrics, face normals and areas; stencil face metrics (`diffusive-metric = stencil`); ghost-cell fill for every BC type; periodic faces (201: the rigid-motion fit of a pair, set up once at every multigrid level) and the invariance of a material's permeability tensor under a pair's rotation under the type-2 gas closure; the ablating wall's per-step env values, its restart state (`bc306-state.dat`) and its output files (`seb.txt`) |
| `numerics/time/` | `Mod_dt` | Local and global time step |
| `numerics/time/explicit/` | `Mod_Explicit`, `Mod_Newstate`, `Lib_Newstate`, `Lib_RK`, `Lib_IRS`, `Mod_Pyrolysis`, `Mod_Darcy` | Iteration loop, state update (`cons`/`prim`), Runge–Kutta stages, residual smoothing; the pyrolysis stage work and energy budget, and the Darcy pressure solve of the type-2 gas closure |
| `numerics/multigrid/` | `Mod_Multigrid`, `Lib_Multigrid`, `Mod_FAS` | Coarse levels, restriction, prolongation; FAS V and W cycles |
| `parallel/` | `Mod_MPI`, `Mod_GhostExchange`, `Mod_Timers` | MPI set-up, block partition, reductions, the stops of the errors (`mpi_stop_all`, `mpi_stop_if_any`, `stop_from_thread`); ghost and chimera exchange, gathers to rank 0; wall-clock timers |
| `physics/` | `Lib_Solid`, `Lib_Pyrolysis`, `Lib_Bprime` | Property interpolation `co_Kappa`, `co_Rho`, `co_Cp`, `co_H` and inversion `co_T`; the pyrolysis property model, kinetics and type-2 closures; the B′ table of the ablating wall |
| `diagnostic/` | `Mod_Diagnostic` | Residual norm, `diagnostic.tec` |

All files are `.f90`. `src/lib/CMakeLists.txt` collects every `.f90` under `src/lib/` with `GLOB_RECURSE`.

---

## Dependencies

```mermaid
graph TD
    FUSS["<b>FUSSL</b><br/>FUSS library"]
    ORION["<b>ORION</b><br/>Tecplot / VTK I/O"]
    FiNeR["<b>FiNeR</b><br/>INI parser"]
    MORPH["<b>MORPH</b><br/>Mesh motion (library MORPHL)"]
    FDeps["PENF · StringiFor · FACE · FLAP · BeFoR64"]
    TecIO["TecIO (optional, USE_TECIO)"]
    OMP["OpenMP (optional, USE_OPENMP)"]
    MPI["MPI (optional, USE_MPI)"]

    FUSS --> ORION
    FUSS --> FiNeR
    FUSS --> MORPH
    FiNeR --> FDeps
    ORION -.-> TecIO
    FUSS -.-> OMP
    FUSS -.-> MPI
```

---

## Module dependencies

The main `use` relations between the modules (every module also uses `base/` and most use `Config_Types_m`; module names carry the prefix `FUSS_`, omitted here):

```mermaid
graph TB
    subgraph driver ["driver/"]
        Procedures["Procedures_m<br/><i>FUSS_type</i>"]
        WSetup["Wrap_Setup"]
        WSolve["Wrap_Solve"]
        WPost["Wrap_Postprocess"]
        Alloc["Mod_Allocate_Data"]
    end

    subgraph config ["config/"]
        ReadIni["Read_Ini"]
        Assign["Assign_Setup"]
    end

    subgraph io ["io/"]
        LoadTable["Load_Table"]
        LoadPyro["Load_Pyrolysis"]
        IOSol["IO_Solution"]
        IOBC["IO_BC"]
        IOWall["IO_Wall"]
        IOProbes["IO_Probes"]
    end

    subgraph numerics ["numerics/"]
        Explicit["Mod_Explicit"]
        DT["Mod_dt"]
        Ghost["Lib_Ghost"]
        Fluxes["Mod_Fluxes"]
        Diff["Lib_Diffusive"]
        DiffTensor["Lib_Diffusive_Tensor"]
        BCF["Mod_BC_Fluxes"]
        Wall["Lib_BC_Fluxes_Wall"]
        WallAbl["Lib_BC_Fluxes_Wall_Ablating"]
        Conn["Lib_BC_Fluxes_Connection"]
        Newstate["Mod_Newstate / Lib_Newstate"]
        RK["Lib_RK"]
        IRS["Lib_IRS"]
        MG["Mod_Multigrid"]
        Metrics["Mod_Metrics"]
        Periodic["Lib_Periodic /<br/>Mod_Periodic_Checks"]
        Recession["Mod_Recession"]
        Pyro["Mod_Pyrolysis"]
        DarcyM["Mod_Darcy"]
    end

    subgraph other ["physics/ · parallel/ · diagnostic/"]
        Solid["Lib_Solid"]
        LibPyro["Lib_Pyrolysis"]
        Bprime["Lib_Bprime"]
        GX["Mod_GhostExchange"]
        MPI["Mod_MPI"]
        Diag["Mod_Diagnostic"]
    end

    Procedures --> WSetup & WSolve & WPost
    WSetup --> LoadTable & LoadPyro & ReadIni & Assign & IOSol & Alloc & MG & IOBC & Metrics & IOProbes & IOWall & Ghost & GX
    WSetup --> Recession & Periodic
    WSolve --> Explicit & MG
    WPost --> IOSol & IOWall & IOProbes & Diag & MG & ReadIni
    Assign --> Newstate
    Explicit --> DT & Ghost & Fluxes & BCF & Newstate & Diag
    Explicit --> Pyro & DarcyM & Recession
    Fluxes --> Diff
    Diff --> Solid
    DarcyM --> DiffTensor & LibPyro
    BCF --> Wall & Conn & WallAbl
    WallAbl --> LibPyro & Bprime
    Pyro --> LibPyro
    Conn --> LibPyro
    Newstate --> RK & IRS & Solid & LibPyro
    IOBC --> Bprime
    IOSol --> Recession
    Metrics --> Periodic
    Ghost --> Wall & GX
    IOWall --> Wall
    IRS --> Ghost
    GX --> MPI
```

---

## Naming

| Pattern | Use | Example |
|---------|-----|---------|
| `FUSS_` | Prefix of every module name | `FUSS_Mod_Fluxes` in `Mod_Fluxes.f90` |
| `Mod_*` | Mostly domain-level drivers and module state (procedure pointers, schedules) | `Mod_Fluxes`, `Mod_Newstate`, `Mod_GhostExchange` |
| `Lib_*` | Mostly routines on a block, face or cell | `Lib_Diffusive`, `Lib_BC_Fluxes_Wall`, `Lib_Solid` |
| `*_m` | Types and parameters | `Global_m`, `Config_Types_m` |
| `Wrap_*` | The three phases of `FUSS_type` | `Wrap_Setup` |
| `IO_*` | File input/output | `IO_Wall` |
| `obj_*` | Settings objects in `Config_Types_m` | `obj_time_scheme`, `obj_io` |
| `*_type` | Derived types | `FUSS_block_type` |

The module name is `FUSS_` plus the file name, except in `config/`: `Registry.f90` holds `FUSS_Input_Registry`, and `Register_IO.f90`, `Register_Numerics.f90`, `Register_Sim_Param.f90`, `Register_Pyrolysis.f90` hold `FUSS_Read_IO`, `FUSS_Read_Numerics`, `FUSS_Read_Sim_Param`, `FUSS_Read_Pyrolysis`. `Register_Darcy.f90` and `Register_Ablation.f90` do not follow this: their modules are `FUSS_Register_Darcy` and `FUSS_Register_Ablation`, `FUSS_` plus the file name, as elsewhere in the tree. Routine names have no prefix.

---

## Solver pipeline

`src/app/main.f90` creates a `FUSS_type` object and a `FUSS_simulation_type`, calls `setup`, then alternates `solve` (one iteration) and `postprocess` while `obj_sim_param%TODO` ≤ 2, and calls `postprocess` once more at the end. `TODO` is 1 for a plain iteration, 2 when output is due or a multigrid level ends, 3 when the run ends; inside a FAS cycle the end of the level-1 budget alone sets 4, which `FAS_Solve` turns into 3 at the end of the cycle (the run then always ends on a cycle boundary).

```mermaid
sequenceDiagram
    participant Main as main.f90
    participant Setup as Wrap_Setup
    participant Solve as Wrap_Solve
    participant Post as Wrap_Postprocess

    Main->>Setup: FUSS%setup(simulation)
    activate Setup
    Setup->>Setup: Load_Table (phase.txt, properties.dat)
    Setup->>Setup: Read_Inifile (input.ini)
    Setup->>Setup: Load_Pyrolysis_Tables (pyrolysis.dat, virgin/char/gas.dat, if [FUSS-Pyrolysis])
    Setup->>Setup: Assign_Setup (schemes, procedure pointers)
    Setup->>Setup: Read_IC (ic.tec, st.tec or restart file)
    alt one grid level
        Setup->>Setup: Setup_Block_Geometry (the blocks and their nodes)
    else levels > 1
        Setup->>Setup: Setup_Data_Structure, Check_IC_Values, Check_State, Setup_Cell_State
        Setup->>Setup: Setup_Multigrid
    end
    Setup->>Setup: Setup_BC (bc.txt, and bc2.txt ... on coarse levels), Check_BC
    Setup->>Setup: Setup_Ablation (bc306-state.dat on restart)
    Setup->>Setup: partition_blocks
    opt one grid level
        Setup->>Setup: Setup_Data_Structure (this rank's blocks), Check_IC_Values, Check_State, Setup_Cell_State
    end
    Setup->>Setup: exchange schedules, Fill_matIDg
    Setup->>Setup: Setup_Metrics (every level; fits each periodic pair's rigid motion)
    Setup->>Setup: Check_Periodic_Permeability (201 faces, gas-closure = type2)
    Setup->>Setup: Setup_Probes, Setup_Output_Solution, Initialize_Wall_File
    Setup->>Setup: Fill_Ghost_Cell, Ablation_Update_Env, Restriction to coarse levels
    deactivate Setup

    loop while TODO ≤ 2
        Main->>Solve: FUSS%solve(simulation, External_Function)
        activate Solve
        Solve->>Solve: Explicit_Step (current level)
        Solve->>Solve: Prolongation (when a coarse level ends)
        deactivate Solve
        Main->>Post: FUSS%postprocess(simulation)
        Note right of Post: residual history, probes, screen,<br/>runtime input.ini, output files
    end

    Main->>Post: FUSS%postprocess(simulation)
    Note right of Post: final output and timing summary
```

The external subroutine passed to `solve` is called at every stage; `main.f90` passes an empty one, hydra uses it for the coupling.

### Explicit step

```mermaid
flowchart TB
    Start([Explicit_Step]) --> Env["Ablation_Update_Env (t^(n+1))<br/>serial, before the parallel region"]
    Env --> DT["Compute_dt<br/>local Δt, global minimum if time-accurate"]
    DT --> Copy["Copy_State (TO = T)"]
    Copy --> Darcy["Solve_Pressure<br/>once per step, before the RK stages (gas-closure = type2)"]

    subgraph RK ["each Runge–Kutta stage"]
        direction TB
        Ghost["Fill_Ghost_Cell<br/>(MPI ghost and chimera exchange)"] --> Diff["Fluxes<br/>interior faces"]
        Diff --> BCF["BC_Fluxes<br/>101/102, 201, 301–307"]
        BCF --> Pyro["Pyrolysis_Stage<br/>kinetics, gas outflow, advection flux, budget ([FUSS-Pyrolysis])"]
        Pyro --> Ext["External_Function"]
        Ext --> Update["RK_Newstate<br/>source qvol, IRS, state update"]
    end

    Darcy --> RK
    RK --> DarcyCorr["Darcy_Mass_Correction (gas-closure = type2)"]
    DarcyCorr --> Res["Compute_Residual (every res-diter)<br/>MPI sum"]
    Res --> Flags["TODO and level switch on rank 0,<br/>broadcast"]
    Flags --> End([return])
```

### Interior face flux

`Fluxes_blk` (`Mod_Fluxes`) loops over the faces of each direction and calls `Diffusive_Flux` (`Lib_Diffusive`):

```mermaid
flowchart LR
    A["Stencil<br/>2 cells across the face<br/>+ 8 tangential neighbours"] --> D["Computational gradient<br/>normal: T₂ − T₁<br/>tangential: central differences"]
    A --> B["Face temperature<br/>½(T₁ + T₂)"]
    B --> C["k_f: co_Kappa at ½(T₁ + T₂) (one material),<br/>the two half cells in series (two materials)"]
    D --> E["Face metric: stencil (the same differences<br/>of the cell centres), or mean of the two cells"]
    E --> G["∇T = Σ_d ∂T/∂ξ_d ∇ξ_d"]
    C --> F["Flux = k A ∇T·n<br/>R₁ −= Flux, R₂ += Flux"]
    G --> F
```

See [Finite Volumes](../theory/numerics/spatial/index.md) for the formulas.

---

## Data structures

```mermaid
classDiagram
    class FUSS_simulation_type {
        +domain(:) FUSS_domain_type
        +IOfield(:) ORION_data
    }
    class FUSS_domain_type {
        +time, dtglobal : real64
        +iter, itermax, mg_level : integer
        +nb, nbound, n_nul : integer
        +n_bf(:,:) : integer
        +blk(:) FUSS_block_type
        +bc(:) FUSS_bc_type
        +nrow(4) : integer
        +bcw(:) bc_wall_type
        +bcc(:) bc_conn_type
        +bch(:) bc_chim_type
        +bca(:) bc_abl_type
        +bcv(:) bc_val_type
        +n_val : integer
        +bcpg(:,:), bcaif(:,:) : real64
        +nul(:) bc_null_type
        +bctr(:) FUSS_bc_tr_type
        +per(:) periodic_pair_type
    }
    class FUSS_block_type {
        +dim : integer
        +node, M, dl, vol, dir, fm, bm
        +T, TO, R, qvol, matID : real64
        +dtlocal : real64
        +RS0, RS1, RS2 : real64
        +chi, chiO, dchi, rho_s, k_s, cp_s, mdot_pg : real64
        +p_pg, p_pgO, eta_prev, eta_st, eta_stO, u_pg, T_prev : real64
    }
    class bc_null_type {
        +b, i, j, k, f : integer
    }
    class FUSS_bc_type {
        +b, i, j, k, f, type, rec : integer
        +bs, is, js, ks, fs, d11..d22 : integer
        +per, aux, tro, val : integer
        +pw, mdot_pg, edot_pg : real64
    }
    class bc_val_type {
        +Tg(6), matIDg : real64
        +Mg1 : FUSS_tensor_3D_type
        +ext_flux, Tw_face, Fc : real64
    }
    class bc_wall_type {
        +qw, Tw, hconv, qrad, Tref, eps : real64
        +BCtime : time_series_type
    }
    class bc_conn_type {
        +chig(:) : real64
        +q_if, qm_if, qh_if : real64
    }
    class bc_chim_type {
        +ni(2) : integer
        +donorID(:,:) : integer
        +volume_fraction(:) : real64
    }
    class bc_abl_type {
        +lambda, Tinf, rhoeUeCH0, hr, qrad_env, hconv_env, Tedge, chem : real64
        +Tw_prev, qw_last, sdot, mdot_ch, Bprime, s_total : real64
        +env : time_table_t
        +env_now(4) : real64
        +pwh(2), twh(2) : real64
    }

    FUSS_simulation_type "1" --> "levels" FUSS_domain_type : domain
    FUSS_domain_type "1" --> "nb" FUSS_block_type : blk
    FUSS_domain_type "1" --> "nbound" FUSS_bc_type : bc
    FUSS_domain_type "1" --> "nrow(1)" bc_wall_type : bcw
    FUSS_domain_type "1" --> "nrow(2)" bc_conn_type : bcc
    FUSS_domain_type "1" --> "nrow(3)" bc_chim_type : bch
    FUSS_domain_type "1" --> "nrow(4)" bc_abl_type : bca
    FUSS_domain_type "1" --> "n_val" bc_val_type : bcv
    FUSS_domain_type "1" --> "n_nul" bc_null_type : nul
    FUSS_domain_type "1" --> "pairs" periodic_pair_type : per
```

`domain(m)` is multigrid level `m` (1 = finest). `bc(:)` has one entry per boundary cell face of `bc.txt` but its null
faces (type 0), in the order of `bc.txt`, and `bc(i)%rec` is the entry's record number in the file (the messages give
it); `nul(:)` holds the null faces, block, cell and face each, in file order (their ghost cells mirror the cell, and
nothing else reads them). `n_bf(b, f)` counts the entries of `bc(:)` on face `f` of block `b`.

An entry of `bc(:)` holds what every rank reads of a face: where it is, its code and, of a connection, the other
block's cell. The values a rank reads or writes only when it works on the face (the ghost stencil `Tg` and `matIDg`,
the ghost metric `Mg1`, the flux of a coupled face `ext_flux`, the wall temperature of the stage `Tw_face`, the share
`Fc` of a connection's flux) are a row of `bcv(:)`, and `bc(i)%val` is the row of entry `i`. From the read of `bc.txt`
to the partition every entry has a row; then `keep_own_values` leaves a rank the rows of the entries it works on,
those of its own blocks and the connections whose source block is its own (it fills and sends their ghost stencil),
in the order of the entries, and gives every other entry row 0, outside the table: a build with bounds checking
stops on a value asked of another rank's face. With one rank every entry keeps its row.

The values that only the faces of some codes use are rows of
four tables beside the records, one row per record of those codes, in the order of the records: `bcw(:)` for the walls
301 to 305 (the values of the data line and the time table of a 301 or 302), `bcc(:)` for the connections (101, and a
periodic face 201, which is stored as one), `bch(:)` for the chimera faces 102 and 104 (their donors), `bca(:)` for the
ablating walls 306 and 307 (their values and their state). `bc(i)%aux` is the row of entry `i` in the table of its
code, 0 for a code without a table (300, 103). The rows of the four tables are numbered in one sequence: table `t` has
`nrow(t)` rows, from `sum(nrow(1:t-1)) + 1` to `sum(nrow(1:t))`, so that the row of one table lies outside the bounds
of every other one. `bcpg(1:6, :)`, on the rows of `bcc(:)`, is the ghost gas-pressure stencil of the connections and
is allocated under `gas-closure = type2` only. After the partition `keep_own_rows` leaves a rank the rows of `bcw(:)`
for the walls of its own blocks and the rows of `bcc(:)` (and of `bcpg`) for the connections it works on, by the rule
of `bcv(:)`, each table from the first row it had; the walls and connections of the other ranks get row 0. `bch(:)`
and `bca(:)` stay whole on every rank: rank 0 writes the gathered state of every ablating wall into its row.

| Array | Bounds | Content |
|-------|--------|---------|
| `T`, `TO` | `1-gc:n+gc` | Temperature, and its value at the start of the iteration |
| `R` | `1-gc:n+gc` | Residual (sum of face fluxes) |
| `qvol`, `matID` | `1-gc:n+gc` | Volumetric source; material index (stored as real) |
| `dtlocal` | `1:n` | Local time step |
| `RS0`, `RS1`, `RS2` | `1-gc:n+gc` | IRS work arrays (allocated with IRS only) |
| `M`, `dl`, `vol` | `1-gc:n+gc` | Metric (rows ∇ξ_d), cell lengths, volume |
| `fm(d)%Mf` | `1:n-1` along `d`, `1:n` in the others | Stencil face metric (3×3) of the interior face between a cell and the next one along `d` (`diffusive-metric = stencil`) |
| `bm(f)` | six block faces | Stencil metrics of the walls (`wM`) and of the block connections (`cM`) that the record owns |
| `node` | `0:n` | Grid nodes |
| `dir(d)%f` | faces normal to `d` | Unit normal `N` and area `A` |
| `chi`, `chiO`, `dchi` | `1-gc:n+gc` (`chiO`, `dchi`: `1:n`) | Reaction advancements (`nsub` components), their start-of-step copy and stage increment ([FUSS-Pyrolysis]) |
| `rho_s`, `k_s`, `cp_s`, `mdot_pg` | `1:n` | Solid density, blended conductivity and specific heat, gas mass flux through the cell's downstream face |
| `p_pg`, `eta_prev`, `eta_st`, `T_prev` | `1-gc:n+gc` (`p_pg`) or `1:n` | Gas pressure (restart/output field) and the extrapolation history of the Darcy pressure solve (`gas-closure = type2`) |
| `u_pg` | `1:n` (3 components) | Cell gas velocity, written for output |

`bctr(:)` is allocated only when the tr-bdf2 pressure step runs (`[FUSS-Darcy] time-scheme = tr-bdf2` without `quasi-steady = true`): one row per open face (306, 307 and the codes of `open-bc-types`), `bc(i)%tro` being the row of entry `i` (0 for any other entry, and in every other run), holding the values of the tr-bdf2 pressure step for that face (its wall pressure and conductance tensor at the step's three states and the step's weighted inflow). The two halves of a connection's face flow over the step are `bcaif(1:2, :)` on the rows of `bcc(:)`, allocated with the step only; a coupled ablating wall's last exchange values are in its row of `bca(:)`.

`bc%per` is 0 for a block connection, the index into `domain%per(:)` for a periodic face (201), -1 read from `bc.txt` before `Setup_Periodic` resolves it.

---

## Build system

| Target | Type | Source |
|--------|------|--------|
| `FUSSL` (alias `FUSSL::FUSSL`) | Library (static by default) | `src/lib/**/*.f90` |
| `FUSS` | Executable, `bin/FUSS` | `src/app/main.f90` |
| `DocGen` | Executable, `bin/DocGen` | `src/app/docgen.f90` |

| Variable | Default | Effect |
|----------|---------|--------|
| `USE_OPENMP` | `OFF` | OpenMP |
| `USE_MPI` | `OFF` | MPI; defines the preprocessor symbol `USE_MPI` |
| `USE_TECIO` | `ON` (ORION option) | TecIO; `install.sh` passes `false` unless `--use-tecio` |
| `CMAKE_BUILD_TYPE` | `RELEASE` | `RELEASE`, `DEBUG` or `TESTING` (`cmake/SetFortranFlags.cmake`) |
| `FETCHCONTENT_SOURCE_DIR_ORION`, `SEMVER_UPDATE` | (none), `OFF` | A local ORION checkout instead of the release; `ALL` selects the newest release of ORION again (`cmake/SemVerDeps.cmake`, `deps.lock`) |
| `FETCHCONTENT_SOURCE_DIR_FINER` | (none) | An external FiNeR clone instead of the submodule `lib/FiNeR` |
| `FUSS_FINER_DEPS` | `FREE` | FiNeR's libraries at their default branches (`FREE`) or at the releases of `FUSS_FINER_BACKUP_PINS` (`BACKUP`) |
| `FUSS_PIN_CHECK` | `FATAL_ERROR` | `WARNING` builds a library off its pin on purpose ([Versioning](versioning.md)) |
| `MORPH_PATH` | `lib/MORPH/` | MORPH source tree; only its library `MORPHL` is built |
| `FUSS_EXE_SUFFIX` | empty (`mpi` preset: `-mpi`) | Suffix of the executables of a build tree |

`install.sh build` also writes a second preset, `mpi`, when gfortran and an Intel MPI are available: its own tree `build-mpi/` and its own executables `bin/FUSS-mpi`, `bin/DocGen-mpi`. See [Installation](../getting-started/installation.md#the-mpi-preset-a-second-build-tree).

When FUSS is added to another CMake project (as in hydra) only `FUSSL` is built; the parent defines ORION and FiNeR, and an ORION selected with SemVerDeps is checked against FUSS's requirement. The executables and the tests are built only when FUSS is the top-level project. See [Installation](../getting-started/installation.md).
