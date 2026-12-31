# CTest for the FUSS test cases: each runs in a copy under the build tree (run_case.sh).
#
# Tiers are expressed through LABELS, as in MOSE (test/TESTING-PLAN.md of MOSE):
#   fast          under a minute each (the tier in about a minute at -j4): the selector of the pre-push check, ctest -L fast
#   validation    comparison with an analytic or reference solution (also the cases of the fast tier that have one)
#   verification  full forms of verification cases (families of grids, long runs): ConvergenceOrder, MultigridSolution; and,
#                 for now, every gate (below); run on request, ctest -L verification
#   smoke         cases without a verifier, 300 iterations: the run must end cleanly (FUSS only; MOSE has none)
#   needs-mpi     registered only with USE_MPI=ON: 2 ranks, or ranks x threads layouts, must give the same output files
#   gate          the gate scripts of test/ (run_physics_gates.sh one test per gate, the restart, guard, runtime-input and
#                 build checks; with USE_MPI=ON the MPI gates, label mpi-gate): ctest -L gate. Each also carries
#                 verification, which keeps them out of the PR tier; a gate that skips a check is reported Not Run (77)
# Second-level tags, as MOSE's: physics (a model or a boundary condition against its solution), numerics (a property of the
# discretisation), implementation (inputs, stops, restart, parallel runs), unit (a program that calls a routine).
#
# The PR tier runs everything except the MPI tier and the full forms of the verification cases:
#   ctest -LE "needs-mpi|verification"
# and, in a build with USE_MPI=ON, the MPI tier:  ctest -L needs-mpi
# The restart test of the Tecplot binary format (.szplt) is registered only with USE_TECIO=ON (ORION's option).

set(_RUN "${CMAKE_CURRENT_SOURCE_DIR}/run_case.sh")
set(_WORK "${CMAKE_CURRENT_BINARY_DIR}/runs")

# fuss_register(NAME TIMEOUT LABELS command...): any test, with its labels and timeout
function(fuss_register NAME TIMEOUT LABELS)
  add_test(NAME ${NAME} COMMAND ${ARGN})
  set_tests_properties(${NAME} PROPERTIES LABELS "${LABELS}" TIMEOUT ${TIMEOUT})
endfunction()

# fuss_add_test(NAME DIR TIMEOUT LABELS [run_case.sh options]): a case of DIR (relative to test/) run by run_case.sh
function(fuss_add_test NAME DIR TIMEOUT LABELS)
  fuss_register(${NAME} ${TIMEOUT} "${LABELS}"
                bash ${_RUN} ${CMAKE_CURRENT_SOURCE_DIR}/${DIR} ${_WORK}/${NAME} $<TARGET_FILE:${solver}> ${ARGN})
endfunction()

# fuss_add_script(NAME SCRIPT TIMEOUT LABELS [args]): `bash SCRIPT <FUSS binary> <work folder> [args]`, SCRIPT relative to test/.
# The scripts of input-io/ and mpi/ run the solver on copies of the test cases and print one CASE line per check
function(fuss_add_script NAME SCRIPT TIMEOUT LABELS)
  fuss_register(${NAME} ${TIMEOUT} "${LABELS}"
                bash ${CMAKE_CURRENT_SOURCE_DIR}/${SCRIPT} $<TARGET_FILE:${solver}> ${_WORK}/${NAME} ${ARGN})
endfunction()

# fuss_add_folder_script(NAME DIR SCRIPT TIMEOUT LABELS): `bash DIR/SCRIPT <DIR> <work folder> <FUSS binary>` (the folder first,
# DIR relative to test/): the scripts of the patch test and of the connection split
function(fuss_add_folder_script NAME DIR SCRIPT TIMEOUT LABELS)
  fuss_register(${NAME} ${TIMEOUT} "${LABELS}"
                bash ${CMAKE_CURRENT_SOURCE_DIR}/${DIR}/${SCRIPT}
                ${CMAKE_CURRENT_SOURCE_DIR}/${DIR} ${_WORK}/${NAME} $<TARGET_FILE:${solver}>)
endfunction()

# fuss_add_mpi_script(NAME SCRIPT TIMEOUT LABELS [args]): as fuss_add_script for a script that launches up to 4 ranks
# itself with `mpirun` (as MOSE's mose_add_mpi_script): CTest keeps 4 processors for it under -j
function(fuss_add_mpi_script NAME SCRIPT TIMEOUT LABELS)
  fuss_add_script(${NAME} ${SCRIPT} ${TIMEOUT} "${LABELS}" ${ARGN})
  set_tests_properties(${NAME} PROPERTIES PROCESSORS 4)
endfunction()

# ===========================================================================
#  Verification cases against analytic or reference solutions (verify.py)
# ===========================================================================
fuss_add_test(QvolPlate          steady-state/qvol_Plate          300 "fast;validation;physics" --verify)
fuss_add_test(TemperaturePlate   steady-state/temperature_Plate   300 "fast;validation;physics" --verify)
fuss_add_test(RadiativeRod       steady-state/radiative_Rod       300 "fast;validation;physics" --verify)
fuss_add_test(ConvectiveQradRod  steady-state/convective_qrad_Rod 300 "fast;validation;physics" --verify)
fuss_add_test(SkewedPlate        steady-state/skewed_Plate        300 "fast;validation;numerics" --verify)
fuss_add_test(MultilayerSlab     steady-state/multilayer_Slab     300 "fast;validation;physics" --verify)
fuss_add_test(MultimatPlate      transient/multimat_Plate         300 "fast;validation;physics" --verify)
fuss_add_test(VariableCpPlate    transient/variable_cp_Plate      300 "fast;validation;physics" --verify)
fuss_add_test(OscillatingRod     transient/oscillating_Rod        300 "fast;validation;physics" --verify)
# about two minutes at one thread: outside the fast tier
fuss_add_test(ConvectivePlate    steady-state/convective_Plate   1200 "validation;physics"      --verify)

# 3-D cells skewed in all three pairs of directions: the time step takes the factor (2 + m + 1/m)/4 of the spectral radius
# of the diffusion operator (verify.py: the step of every cell against a replica, in both passes)
fuss_add_test(Skewed3D           numerics-features/skewed_3D      300 "fast;validation;numerics" --verify)

# Chimera edges: a linear field on a sheared chimera pair (two chimera faces meeting at an edge in each block), walls
# consistent with it, is preserved to round-off (the ghost row beyond an edge is extrapolated, not copied)
fuss_register(ChimeraEdge 300 "fast;validation;numerics"
              bash ${CMAKE_CURRENT_SOURCE_DIR}/mpi/bit-identity/chimera_edge.sh $<TARGET_FILE:${solver}> ${_WORK}/ChimeraEdge)

# Linear-field patch test of the diffusive fluxes (stencil metric exact on non-smooth meshes, 22 families, the metric-mean
# part, and the conservation of the connection fluxes), and the same mesh as one block and as two blocks joined by a
# connection (one flux per face)
fuss_add_folder_script(PatchTest       numerics-features/patch_test       run_patch.sh 300 "fast;validation;numerics")
fuss_add_folder_script(ConnectionSplit numerics-features/connection_split run_split.sh 300 "fast;numerics")
# Null faces on the six wall faces of a block, run with glibc's fill of new blocks on and its per-thread cache off: the
# cell of each null face holds 0 in the wall file, not a value left unwritten (Not Run where the allocator does not fill)
fuss_add_folder_script(NullWallFace    numerics-features/null_wall_face   run_null_face.sh 300 "fast;implementation")
set_tests_properties(NullWallFace PROPERTIES SKIP_RETURN_CODE 77)
# Periodic faces (201): one sector of a helical annular wall, as two blocks and as one block periodic with itself, against
# the full ring of 101 connections (both metrics, to round-off), symmetric sides as the control, a wrong pairing stopped
fuss_add_folder_script(PeriodicSector  numerics-features/periodic_sector  run_sector.sh 300 "fast;validation;numerics")
# Left-handed blocks: four decks of the suite and their mirror images (one axis negated as text in the committed deck,
# the deck's law mirrored with it) give the same output files but the sign of that axis's coordinates and of the gas
# velocity's component along it
fuss_add_folder_script(MirrorLeftHanded numerics-features/mirror       run_mirror.sh 600 "validation;numerics")
# Opposite-handed blocks: eight decks cut into two blocks, and the same cuts with block 2's index running the other way
# along i, j or k (the two blocks numbered with opposite hands), give the same outputs under the inverse renumbering,
# within bounds measured from the solver's own round-off (numerics-features/mirror/README.md)
fuss_add_folder_script(OppositeHanded   numerics-features/mirror       run_reversed.sh 600 "validation;numerics")

# Stability limit of the time step (vnn 0.5 for euler, 0.628 for RK3, with the skew factor on rhombohedral cells): a noisy
# constant field on Cartesian and skewed 16^3 boxes stays bounded for 500 iterations just under the limits and stops just over
# them (test/numerics-features/vnn_stability; its decks come from the generator of test/verification/convergence-order)
fuss_add_script(VnnStability numerics-features/vnn_stability/run.sh 300 "fast;numerics")

# ===========================================================================
#  Verification tier: families of grids, run on request (ctest -L verification)
# ===========================================================================
# Observed order of the discretisation on meshes that are not smooth (pois2 and harm2 on rand, jump, shear at N = 16, 32, 64:
# p(L2) >= 1.8, p(Linf) >= 1.6 on the finest pair), and the FAS W and W + IRS solution against the single-grid one
# (<= 1e-6 K) (test/verification/convergence-order/run.sh)
fuss_add_script(ConvergenceOrder  verification/convergence-order/run.sh 1800 "verification;numerics" order)
fuss_add_script(MultigridSolution verification/convergence-order/run.sh  900 "verification;numerics" fas)
set_tests_properties(ConvergenceOrder PROPERTIES PROCESSORS 6)   # its six cases run in parallel

# ===========================================================================
#  Set-up checks, inputs, stops, restart (fast, implementation)
# ===========================================================================
# Checks of the mesh at set-up and the type of the mesh (test/mesh-checks/run.sh): a block one cell thick in k joined to a
# 3-D block, a wedge next to a plane block, a cell folded at a corner (2-D and 3-D), the first ghost layer behind a chimera
# face turned over, and the same mesh with a wall there
fuss_register(MetricChecks 600 "fast;validation;implementation"
              bash ${CMAKE_CURRENT_SOURCE_DIR}/mesh-checks/run.sh $<TARGET_FILE:${solver}> ${_WORK}/MetricChecks)

# A block one cell across stops the set-up (connection to a block of one cell across its face; one cell in a direction whose
# lines are not orthogonal to the others), the exact thin blocks run (test/mesh-checks/thin-blocks.sh)
fuss_add_script(ThinBlocks mesh-checks/thin-blocks.sh 300 "fast;implementation")

# Input checks and stops: the values of input.ini are checked and every error ends the run with exit code 1; input.ini read
# again during the run (ini-error); the errors of bc.txt, time tables, probes, the initial condition and the registry
fuss_add_script(InputChecks  input-io/input-checks.sh  300 "fast;implementation")
fuss_add_script(RuntimeInput input-io/runtime-input.sh 300 "fast;implementation")
fuss_add_script(ExitCodes    input-io/exit-codes.sh    300 "fast;implementation")

# decomposition-map: the rank of every block from a file of INPUT/ (one rank here; MPIDecompositionMap with MPI)
fuss_add_script(DecompositionMap input-io/decomposition-map.sh 300 "fast;implementation")

# Restart: the run split in two writes the files of the run in one go, byte for byte, in every format (the counters stored
# with the solution); the .szplt case needs TecIO
fuss_add_script(Restart input-io/restart.sh 600 "fast;implementation" core)
if (USE_TECIO)
  fuss_add_script(RestartBinary input-io/restart.sh 300 "fast;implementation" szplt)
endif()

# Outputs replaced only by complete files (atomic-output): a failed output warns and leaves the previous file, nosync,
# false (in place), the default of hydra (the driver unit/atomic_default_check.f90), the temporary files of a stopped run
# removed at the start and at the end of a run, a value not allowed refused
add_fortran_executable(atomic_default_check unit/atomic_default_check.f90)
fuss_register(AtomicOutput 300 "fast;implementation"
              bash ${CMAKE_CURRENT_SOURCE_DIR}/input-io/atomic-output.sh $<TARGET_FILE:${solver}> ${_WORK}/AtomicOutput
              $<TARGET_FILE:atomic_default_check>)
# The restart state of the ablating walls (bc306-state.dat) under the same rule: its temporary file removed at the start,
# true and nosync through the temporary name, false in place, the same bytes whatever the value
fuss_add_script(AtomicAblationState input-io/atomic-ablation-state.sh 300 "fast;implementation")

# A full disk (input-io/full-disk.sh): the third solution in a row not written stops the run; a row of the residual history or of
# a probe that cannot be written is lost whole, and the file goes on when there is space (the driver unit/rows_check.f90)
add_fortran_executable(rows_check unit/rows_check.f90)
target_sources(rows_check PRIVATE unit/file_limit.c)
fuss_register(FullDisk 300 "fast;implementation"
              bash ${CMAKE_CURRENT_SOURCE_DIR}/input-io/full-disk.sh $<TARGET_FILE:${solver}> ${_WORK}/FullDisk
              $<TARGET_FILE:rows_check>)

# ===========================================================================
#  Unit programs
# ===========================================================================
# Cell volume (CellVolume): a unit check of the volume of Compute_Metric_Tensor, the integral of det J of the trilinear cell,
# against its exact value on cells with twisted faces, a non-convex cell, a collapsed edge, 2-D, wedge and left-handed cells,
# and on a twisted mesh against the volume enclosed by its boundary faces; a cell whose volume has not the sign of det A at
# its centre raises the flag of degenerate or inverted cells
add_fortran_executable(cell_volume_check unit/cell_volume_check.f90)
add_test(NAME CellVolume COMMAND cell_volume_check)
set_tests_properties(CellVolume PROPERTIES LABELS "fast;numerics;unit" TIMEOUT 60)

# Geometry bundle of a static block (MorphBundle): after the set-up the adapter frees the block's MORPH bundle; the update
# entry then refuses the block with the library's message instead of reading freed arrays, and a second set-up builds it
add_fortran_executable(morph_bundle_check unit/morph_bundle_check.f90)
add_test(NAME MorphBundle COMMAND morph_bundle_check)
set_tests_properties(MorphBundle PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60)

# Order of rounding (VolatileOrder): a difference stored in a VOLATILE variable and read back is rounded as written, also
# with -ffast-math, which lets the compiler evaluate (q - c1) - (c2 - c1) as q - c2; Compute_Metric_Tensor takes its node
# differences so. The values come from the command line (no folding).
add_fortran_executable(volatile_order_check unit/volatile_order_check.f90)
add_test(NAME VolatileOrder COMMAND volatile_order_check 1 18014398509481984 3)
set_tests_properties(VolatileOrder PROPERTIES LABELS "fast;numerics;unit" TIMEOUT 60)

# Reader of the property tables (TableReader): Read_Points_Table gives every zone of a table of three materials the rows of
# the file at the indices 1:N, bit for bit against a list-directed read, and refuses a call that asks for one column more
add_fortran_executable(table_reader_check unit/table_reader_check.f90)
add_test(NAME TableReader COMMAND table_reader_check
         ${CMAKE_CURRENT_SOURCE_DIR}/steady-state/multilayer_Slab/INPUT/properties.dat 4)
set_tests_properties(TableReader PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60)

# The step a coupler drives stage by stage (SharedStep): Shared_Step_Begin, _Stage and _End take Explicit_Step's step, bit
# for bit, one path per process (the module state of pyrolysis, Darcy and the ablating walls is the process's): the state
# after every step and every file of OUTPUT/. SharedStep: oscillating_Rod (a wall temperature that follows a time table),
# euler, RK2, RK3. SharedStepFeatures: pyrolysis type 1, type 2 (a new run's double pass, a restart), the ablating walls
# 306 (static, receding) and 307, mesh motion (translation, prescribed)
add_fortran_executable(shared_step_check unit/shared_step_check.f90)
fuss_register(SharedStep 120 "fast;numerics;unit"
              bash ${CMAKE_CURRENT_SOURCE_DIR}/unit/shared_step.sh $<TARGET_FILE:shared_step_check>
              ${CMAKE_CURRENT_SOURCE_DIR} ${_WORK}/SharedStep $<TARGET_FILE:${solver}> conduction)
fuss_register(SharedStepFeatures 900 "numerics;unit"
              bash ${CMAKE_CURRENT_SOURCE_DIR}/unit/shared_step.sh $<TARGET_FILE:shared_step_check>
              ${CMAKE_CURRENT_SOURCE_DIR} ${_WORK}/SharedStepFeatures $<TARGET_FILE:${solver}> features)
# its reds: Begin without the hook differs on a new type-2 run; a run that is not time-accurate is refused
fuss_register(SharedStepRed 300 "numerics;unit"
              bash ${CMAKE_CURRENT_SOURCE_DIR}/unit/shared_step.sh $<TARGET_FILE:shared_step_check>
              ${CMAKE_CURRENT_SOURCE_DIR} ${_WORK}/SharedStepRed $<TARGET_FILE:${solver}> features)
set_property(TEST SharedStepRed APPEND PROPERTY ENVIRONMENT "SHARED_STEP_SELFTEST=1")
# a stage evaluated more than once (Open, retries with other exchange values, Update) is the stage
fuss_register(SharedStepRetry 900 "numerics;unit"
              bash ${CMAKE_CURRENT_SOURCE_DIR}/unit/shared_step.sh $<TARGET_FILE:shared_step_check>
              ${CMAKE_CURRENT_SOURCE_DIR} ${_WORK}/SharedStepRetry $<TARGET_FILE:${solver}> retry)

# Sizes of the memory model's types (TypeSizes): storage_size of every derived type whose size test/tools/memmodel.py
# takes from test/tools/types_layout.py, compiled with the tests (unit/type_sizes.f90), against the parser's sizes of the
# same sources (this tree's src/lib/base and MORPH_PATH's); every type the model sizes must be among them
add_fortran_executable(type_sizes unit/type_sizes.f90)
target_link_libraries(type_sizes PRIVATE MORPHL)
add_test(NAME TypeSizes COMMAND python3 -I ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_type_sizes.py $<TARGET_FILE:type_sizes>
         --fuss ${CMAKE_SOURCE_DIR}/src/lib/base --morph ${MORPH_PATH}/src/lib/base --model ${CMAKE_CURRENT_SOURCE_DIR}/tools/memmodel.py)
set_tests_properties(TypeSizes PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60)

# Rows of the tables beside the boundary records (TableRows): Allocate_BC numbers the rows of the four tables in one
# sequence and Next_Row gives a record the next row of the table of its code, so the row of a record lies inside its
# own table and outside every other one (a build with bounds checking stops on a row asked of another code's table)
add_fortran_executable(table_rows_check unit/table_rows_check.f90)
add_test(NAME TableRows COMMAND table_rows_check)
set_tests_properties(TableRows PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60)

# Rows a rank keeps after the partition (OwnRows): the values of the records it works on (its blocks' records and the
# connections whose source block is its own) and the rows of its walls and of those connections in their tables;
# every other record gets row 0, outside the tables; on a list of records written by hand, as each rank of a run.
# OwnRowsLost: a record of the rank without a row of values (the blocks given to the ranks twice) stops the run;
# OwnTableRowsLost: so does a wall of the rank without a row of its table (on three ranks, one of them finding the record:
# OwnRowsLostMPI and OwnTableRowsLostMPI, in the MPI tier)
add_fortran_executable(own_rows_check unit/own_rows_check.f90)
add_test(NAME OwnRows COMMAND own_rows_check)
set_tests_properties(OwnRows PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60)
add_test(NAME OwnRowsLost COMMAND own_rows_check lost)
set_tests_properties(OwnRowsLost PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60
                     PASS_REGULAR_EXPRESSION "STOP: keep_own_values: a record of this rank has no row of values"
                     FAIL_REGULAR_EXPRESSION "OwnRows: FAIL")
add_test(NAME OwnTableRowsLost COMMAND own_rows_check lostrow)
set_tests_properties(OwnTableRowsLost PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60
                     PASS_REGULAR_EXPRESSION "STOP: keep_own_rows: a wall or a connection of this rank has no row"
                     FAIL_REGULAR_EXPRESSION "OwnRows: FAIL")

# The columns of the remaps' per-face work arrays (RemapColumns): one per wall face of the rank, then one per shared
# face, none for any other record; the wall temperatures hold the wall columns only; the face maps, one per block face
# that holds a record; the conduction remap's test of a wall temperature against the properties table ([Tmin, Tmax),
# false for a NaN)
add_fortran_executable(remap_columns_check unit/remap_columns_check.f90)
add_test(NAME RemapColumns COMMAND remap_columns_check)
set_tests_properties(RemapColumns PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60
                     PASS_REGULAR_EXPRESSION "RemapColumns: PASS"
                     FAIL_REGULAR_EXPRESSION "RemapColumns: FAIL")

# The rows of a neighbour block's gas histories the pyrolysis remap keeps at the shared faces (RemapRows): one per
# shared face of a receding block of the rank, each face its own row, none in a run whose mesh does not move, without
# the pressure model, or of one block without a shared face; and its per-face work arrays: a column per wall face, per
# wall or shared face
add_fortran_executable(remap_rows_check unit/remap_rows_check.f90)
add_test(NAME RemapRows COMMAND remap_rows_check)
set_tests_properties(RemapRows PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60
                     PASS_REGULAR_EXPRESSION "RemapRows: PASS"
                     FAIL_REGULAR_EXPRESSION "RemapRows: FAIL")

# The block audit of the pyrolysis remap (RemapAudit), on hand-made states of one block whose cell receives through a
# shared face: a block without reactive solid and stored gas that receives both passes (its tolerance holds what
# crossed the face), a block with content passes; the energies with a temperature in the table under both gas
# closures, and the recovery of a cell inside it; the wall temperatures at which a material has a state.
# RemapAuditStop, RemapAuditStopZero, RemapAuditNaN: an imbalance of the block with content, of the block without, and
# a NaN stop the run (on three ranks, one of them finding it: RemapAuditStopMPI, in the MPI tier); RemapRecoverStop: the
# recovery of a cell whose energy lies above the table stops it. Each of the three passes on the stop together with the
# audit's own line of sums, whose printed values are the closed form of what crossed the face: the energy QF(1) dV =
# 1.3650E-01 in the block with content, the reactive solid (QF(6) + QF(7)) dV = 4.2354E-07 in the block without (a NaN
# on its left with the NaN), in either order of the two lines; a line of another quantity fails it
add_fortran_executable(remap_audit_check unit/remap_audit_check.f90)
set(_audit_stop "STOP: pyrolysis remap: a block failed its conservation audit")
set(_audit_sums_e "V_old = +1\\.3650E-01, sum of boundary sweeps = +1\\.3650E-01")
set(_audit_sums_m "V_old = +4\\.2354E-07, sum of boundary sweeps = +4\\.2354E-07")
set(_audit_sums_n "V_old = +NaN, sum of boundary sweeps = +4\\.2354E-07")
add_test(NAME RemapAudit COMMAND remap_audit_check)
set_tests_properties(RemapAudit PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60
                     PASS_REGULAR_EXPRESSION "RemapAudit: PASS"
                     FAIL_REGULAR_EXPRESSION "RemapAudit: FAIL")
add_test(NAME RemapAuditStop COMMAND remap_audit_check imbalance)
set_tests_properties(RemapAuditStop PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60
                     PASS_REGULAR_EXPRESSION "${_audit_sums_e}.*${_audit_stop};${_audit_stop}.*${_audit_sums_e}"
                     FAIL_REGULAR_EXPRESSION "RemapAudit: FAIL;the reactive solid remapped;the gas remapped")
add_test(NAME RemapAuditStopZero COMMAND remap_audit_check imbalance0)
set_tests_properties(RemapAuditStopZero PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60
                     PASS_REGULAR_EXPRESSION "${_audit_sums_m}.*${_audit_stop};${_audit_stop}.*${_audit_sums_m}"
                     FAIL_REGULAR_EXPRESSION "RemapAudit: FAIL;the energy remapped;the gas remapped")
add_test(NAME RemapAuditNaN COMMAND remap_audit_check nan)
set_tests_properties(RemapAuditNaN PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60
                     PASS_REGULAR_EXPRESSION "${_audit_sums_n}.*${_audit_stop};${_audit_stop}.*${_audit_sums_n}"
                     FAIL_REGULAR_EXPRESSION "RemapAudit: FAIL;the energy remapped;the gas remapped")
add_test(NAME RemapRecoverStop COMMAND remap_audit_check recover)
set_tests_properties(RemapRecoverStop PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60
                     PASS_REGULAR_EXPRESSION "the remapped energy of block 1, cell .1, 1, 1. has no temperature in its table"
                     FAIL_REGULAR_EXPRESSION "RemapAudit: FAIL")

# The exchange of entry values with a selection of receiving blocks (EntryValues): on three ranks the entries of the
# selected blocks travel, in pairs per rank pair, a rank pair with none posts nothing, the others keep their values,
# and a send entry gives its source face and receiving block (EntryValuesMPI, in the MPI tier); on one process nothing
# travels
add_fortran_executable(entry_values_check unit/entry_values_check.f90)
add_test(NAME EntryValues COMMAND entry_values_check)
set_tests_properties(EntryValues PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60
                     PASS_REGULAR_EXPRESSION "EntryValues: PASS"
                     FAIL_REGULAR_EXPRESSION "EntryValues: FAIL")

# Count of an MPI message (MessageCount): message_count multiplies the factors in 64 bits; the count is returned at
# 2**31 - 1 and below, and the run stops with exit code 1 and the message just above it, on a negative factor and past
# 64 bits
add_fortran_executable(message_count_check unit/message_count_check.f90)
add_test(NAME MessageCount COMMAND message_count_check)
set_tests_properties(MessageCount PROPERTIES LABELS "fast;implementation;unit" TIMEOUT 60)

# Associate names and OpenMP (OmpAssociateNames): in this tree's src/, in MORPH_PATH's and in the unit programs no name of
# an ASSOCIATE or SELECT TYPE construct crosses an OpenMP construct (check_associate_omp.py, which runs its self-test
# first). Such code conforms, and ifx 2023.1 and 2024.1.0 compile some of it wrong (docs/getting-started/installation.md);
# the pull-request check builds with gfortran only, so it reads the sources instead
fuss_register(OmpAssociateNames 60 "fast;implementation"
              python3 -I ${CMAKE_CURRENT_SOURCE_DIR}/check_associate_omp.py
              ${CMAKE_SOURCE_DIR}/src ${MORPH_PATH}/src ${CMAKE_CURRENT_SOURCE_DIR}/unit)

# ===========================================================================
#  Smoke runs of the cases without a verifier
# ===========================================================================
foreach(_c nominal irs mg1 mg2 mg3 mg_irs fas_v fas_w fas_w_irs)
  fuss_add_test(ResidualConvergence_${_c} numerics-features/residual_convergence/${_c} 300 "smoke" --iters 300)
endforeach()
fuss_add_test(Chimera          numerics-features/chimera                300 "smoke" --iters 300)
fuss_add_test(ChimeraMG        numerics-features/chimera_mg             300 "smoke" --iters 300)
fuss_add_test(AnisotropicPlate numerics-features/anisotropic_Plate      300 "smoke" --iters 300)
fuss_add_test(TimeConvergence  numerics-features/time_convergence/simdir 300 "smoke" --iters 100)
# Material jumps inside a block: the 4-layer liner at vnn 0.5 (series face conductivities and the face-conductivity time step)
fuss_add_test(MultimatLiner    numerics-features/multimat_liner         300 "smoke" --iters 300)

# The FAS keys must be inert outside a cycle: cycle = none with every FAS key set
# must reproduce the plain multigrid run byte for byte
fuss_add_test(MultigridNoneInert numerics-features/residual_convergence/mg3 300 "smoke" --iters 300 --none-inert)

# ===========================================================================
#  MPI tier (needs-mpi): registered only in builds with USE_MPI=ON
#  1 process against 2 ranks, and ranks x threads layouts; the scripts launch the ranks themselves (mpirun)
# ===========================================================================
if (USE_MPI)
  fuss_add_test(ChimeraMPI   numerics-features/chimera                      300 "needs-mpi;implementation" --iters 300 --mpi 2)
  fuss_add_test(ChimeraMGMPI numerics-features/chimera_mg                   300 "needs-mpi;implementation" --iters 300 --mpi 2)
  fuss_add_test(MultigridMPI numerics-features/residual_convergence/mg_irs  300 "needs-mpi;implementation" --iters 300 --mpi 2)
  fuss_add_test(FASMPI       numerics-features/residual_convergence/fas_w_irs 300 "needs-mpi;implementation" --iters 300 --mpi 2)
  fuss_add_test(MultimatLinerMPI numerics-features/multimat_liner          300 "needs-mpi;implementation" --iters 300 --mpi 2)
  # the periodic pair of the sector across two ranks: the output files of the serial run
  fuss_register(PeriodicSectorMPI 300 "needs-mpi;implementation"
                bash ${CMAKE_CURRENT_SOURCE_DIR}/numerics-features/periodic_sector/run_sector.sh
                ${CMAKE_CURRENT_SOURCE_DIR}/numerics-features/periodic_sector ${_WORK}/PeriodicSectorMPI $<TARGET_FILE:${solver}> --mpi 2)
  set_tests_properties(PeriodicSectorMPI PROPERTIES PROCESSORS 2)
  # the two periodic decks of MirrorLeftHanded (two blocks each) and their mirror images on two ranks
  fuss_register(MirrorLeftHandedMPI 600 "needs-mpi;implementation"
                bash ${CMAKE_CURRENT_SOURCE_DIR}/numerics-features/mirror/run_mirror.sh
                ${CMAKE_CURRENT_SOURCE_DIR}/numerics-features/mirror ${_WORK}/MirrorLeftHandedMPI $<TARGET_FILE:${solver}> --mpi 2)
  set_tests_properties(MirrorLeftHandedMPI PROPERTIES PROCESSORS 2)
  # the eight decks of OppositeHanded and their reversed cuts on two ranks, each rank owning a block
  fuss_register(OppositeHandedMPI 600 "needs-mpi;implementation"
                bash ${CMAKE_CURRENT_SOURCE_DIR}/numerics-features/mirror/run_reversed.sh
                ${CMAKE_CURRENT_SOURCE_DIR}/numerics-features/mirror ${_WORK}/OppositeHandedMPI $<TARGET_FILE:${solver}> --mpi 2)
  set_tests_properties(OppositeHandedMPI PROPERTIES PROCESSORS 2)

  # The same output bits on 1x1, 1x4, 2x1, 4x1 and 2x2 (ranks x threads) on a box of 4 blocks and a chimera pair
  fuss_add_mpi_script(MPIBitIdentity       mpi/bit-identity/run.sh        900 "needs-mpi;implementation")
  # MPI calls only from the main thread (MPI_THREAD_FUNNELED): a probe library preloaded into the solver counts the calls made
  # by the other threads (2x2, 2x4 and 2x2 with IRS, ranks x threads); Linux only (LD_PRELOAD)
  if (CMAKE_SYSTEM_NAME STREQUAL "Linux")
    find_package(Threads REQUIRED)
    add_library(mpi_thread_probe MODULE mpi/thread-funnel/mpi_thread_probe.c)
    target_link_libraries(mpi_thread_probe PRIVATE ${CMAKE_DL_LIBS} Threads::Threads)
    set_target_properties(mpi_thread_probe PROPERTIES LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
    fuss_add_mpi_script(MPIThreadFunnel mpi/thread-funnel/run.sh 600 "needs-mpi;implementation")
    set_property(TEST MPIThreadFunnel APPEND PROPERTY ENVIRONMENT "FUSS_MPI_THREAD_PROBE=$<TARGET_FILE:mpi_thread_probe>")
  endif()
  fuss_add_mpi_script(MPIRuntimeInput      input-io/mpi-runtime-input.sh  300 "needs-mpi;implementation")
  fuss_add_mpi_script(MPIExitCodes         input-io/mpi-exit-codes.sh     300 "needs-mpi;implementation")
  fuss_add_mpi_script(MPIRestart           input-io/mpi-restart.sh        300 "needs-mpi;implementation")
  # the exchange history of a 307 face under tr-bdf2 on 2 ranks (the face on rank 0 and on rank 1) and its restart there
  fuss_add_mpi_script(MPIRestart307        input-io/mpi-restart-307.sh    300 "needs-mpi;implementation")
  # the tr-bdf2 fallback of a set of joined blocks split across 2 and 3 ranks, byte for byte against 1 rank
  fuss_add_mpi_script(MPITrbdf2Fallback    input-io/mpi-trbdf2-fallback.sh 300 "needs-mpi;implementation")
  fuss_add_mpi_script(MPIDecompositionMap  input-io/mpi-decomposition-map.sh 300 "needs-mpi;implementation")
  # the stage-by-stage step on two ranks: each path's state on every rank and OUTPUT/, byte for byte
  fuss_register(SharedStepMPI 600 "needs-mpi;unit"
                bash ${CMAKE_CURRENT_SOURCE_DIR}/unit/shared_step.sh $<TARGET_FILE:shared_step_check>
                ${CMAKE_CURRENT_SOURCE_DIR} ${_WORK}/SharedStepMPI $<TARGET_FILE:${solver}> mpi)
  set_tests_properties(SharedStepMPI PROPERTIES PROCESSORS 2)
  # the stops of OwnRowsLost and OwnTableRowsLost on three ranks, rank 1 alone finding a record without its row: every
  # rank stops, with exit code 1 and its STOP line, within the script's time limit (own_rows_mpi.sh)
  fuss_register(OwnRowsLostMPI 120 "needs-mpi;implementation;unit"
                bash ${CMAKE_CURRENT_SOURCE_DIR}/unit/own_rows_mpi.sh $<TARGET_FILE:own_rows_check>
                ${_WORK}/OwnRowsLostMPI values)
  set_tests_properties(OwnRowsLostMPI PROPERTIES PROCESSORS 3)
  fuss_register(OwnTableRowsLostMPI 120 "needs-mpi;implementation;unit"
                bash ${CMAKE_CURRENT_SOURCE_DIR}/unit/own_rows_mpi.sh $<TARGET_FILE:own_rows_check>
                ${_WORK}/OwnTableRowsLostMPI rows)
  set_tests_properties(OwnTableRowsLostMPI PROPERTIES PROCESSORS 3)
  # the exchange of entry values with a selection of receiving blocks on three ranks: every rank's PASS line within the
  # script's time limit (entry_values_mpi.sh)
  fuss_register(EntryValuesMPI 120 "needs-mpi;implementation;unit"
                bash ${CMAKE_CURRENT_SOURCE_DIR}/unit/entry_values_mpi.sh $<TARGET_FILE:entry_values_check>
                ${_WORK}/EntryValuesMPI)
  set_tests_properties(EntryValuesMPI PROPERTIES PROCESSORS 3)
  # the stop of RemapAuditStop on three ranks, rank 1 alone finding a block that does not balance, through the audit
  # and through the stop given each rank's verdict: every rank stops, with exit code 1 and its STOP line, within the
  # script's time limit (remap_audit_mpi.sh)
  fuss_register(RemapAuditStopMPI 120 "needs-mpi;implementation;unit"
                bash ${CMAKE_CURRENT_SOURCE_DIR}/unit/remap_audit_mpi.sh $<TARGET_FILE:remap_audit_check>
                ${_WORK}/RemapAuditStopMPI)
  set_tests_properties(RemapAuditStopMPI PROPERTIES PROCESSORS 3)
endif()

# ===========================================================================
#  Gate scripts (gate): the scripts of test/ run by hand, under CTest
#  ctest -L gate (all), ctest -R Gate_Pyrolysis -V (one); every gate also carries verification (outside the PR tier)
# ===========================================================================
# Each runs in its own folder runs/gates/<test name>, on this tree's executable ($<TARGET_FILE>); exit code 77 is a skip
# (a check the script could not run), which ctest reports as Not Run. FUSS_GATE_WORK moves the folders: a build tree on
# NFS slows the gates that write at every iteration by 10 to 200 times (measured 2026-11-26), use a local disk there
set(FUSS_GATE_WORK "${_WORK}/gates" CACHE PATH "Folder of the work folders of the gate tests (default: runs/gates of the build tree)")
set(_GATES "${FUSS_GATE_WORK}")
if (USE_MPI)
  set(_FUSS_PRESET mpi)        # the preset check_build_config.sh compares this tree with
else()
  set(_FUSS_PRESET default)
endif()
set(FUSS_GATE_THREADS 8 CACHE STRING "Threads of the cross-thread legs of the gates (pyrolysis, determinism): their PROCESSORS")

# fuss_add_gate(NAME TIMEOUT LABELS command...): a gate script, with SKIP_RETURN_CODE 77 and no __pycache__ written
function(fuss_add_gate NAME TIMEOUT LABELS)
  fuss_register(${NAME} ${TIMEOUT} "${LABELS}" ${ARGN})
  set_tests_properties(${NAME} PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT
    "PYTHONDONTWRITEBYTECODE=1;FUSS_GATE_PRESET=${_FUSS_PRESET};FUSS_GATE_P8_THREADS=${FUSS_GATE_THREADS};FUSS_GATE_XTHREADS=${FUSS_GATE_THREADS}")
endfunction()

# Physics gates: `run_physics_gates.sh -c <gate>` per gate, 1 thread. TIMEOUT >= 5 x the walls of 2026-11-26 (a lab workstation,
# 1 thread, work folders on a local disk: the hand runs and this registration's first ctest run; ATC 2.2 and 2.3 on 200
# cells: 577 s and 1288 s solver walls; pyrolysis with its 0-D and conduction ladder rungs: 109 s), at least 300 s.
# DarcyTrbdf2Fallback 900 s: nine solver runs of the kinetic slab (the pressure-drop deck checked, then it and the
# finest rung of the second ladder with each of the two pressure solvers at 1 and at FUSS_GATE_XTHREADS threads,
# compared byte for byte). Measured on a 24-core machine: alone 154.74 s (load 2.48 to 2.90), 273.91 s (6.54 to 9.91)
# and 281.91 s (9.05 to 12.61), through ctest alone 175.55 s (6.25 to 10.05), in a run of the whole gate tier a stop at
# the 300 s it had (20 to 22 processes busy); on a 48-core machine, in a run of the whole tier, 276.23 s (the tier's
# load 35.0 at its start, 34.6 at its end)
# Receding 700 s, RecedingWave 400 s and RecedingAll 5400 s: 5 x the larger of two walls of 2026-12-30, rounded up
# to the next 100 s (one gate at a time, 1 thread, work folders on a local disk; with the sync of the default writer,
# then without it): Receding 133.5 s and 132.6 s, RecedingWave 76.5 s and 75.2 s, RecedingAll 1055.9 s and 1064.8 s
set(_PHYSICS_GATES
  Freestream:freestream:300 Conservation:conservation:300 Bc303Qrad:bc303_qrad:300 Bc303Qrad1d:bc303_qrad_1d:300
  RadiationEquilibrium:radiation_equilibrium:300 ConjugateTwoLayer:conjugate_two_layer:300
  ConjugateReceding:conjugate_receding:300 ConjugateRecedingT2:conjugate_receding_t2:300 Receding:receding:700
  ResidualConvergence:residual_convergence:1500 Pyrolysis:pyrolysis:600
  Pyrolysis103:pyrolysis_103:300 PyrolysisTwoLayer:pyrolysis_two_layer:300
  DarcySealedNosource:darcy_sealed_nosource:300 DarcyMassBalance1d:darcy_mass_balance_1d:300
  DarcySealedProfile:darcy_sealed_profile:300 DarcyKlinkenberg:darcy_klinkenberg:300
  DarcyTensorLinear2d:darcy_tensor_linear_2d:300 Darcy0d:darcy_0d:300 DarcyAtc2ChemistryOff:darcy_atc2_chemistry_off:300
  BenchPressureTransient:bench_pressure_transient:300 BenchTranspiration:bench_transpiration:300
  BenchSharpFront:bench_sharp_front:300 BenchBaumAtreya:bench_baum_atreya:300 BenchZhang2010:bench_zhang2010:300
  AblationZeroBlowing:ablation_zero_blowing:300 AblationSebClosure:ablation_seb_closure:300
  Ablation306Static:ablation_306_static:400 AblationAtc21:ablation_atc21:300
  AblationNodeshiftInert:ablation_nodeshift_inert:300 AblationRemapUniform:ablation_remap_uniform:300
  AblationAtc22:ablation_atc22:3000 AblationAtc23:ablation_atc23:6600 AblationCoupled307:ablation_coupled307:300
  AblationSmoothing:ablation_smoothing:300 AblationRecedingFront:ablation_receding_front:300
  AblationWallOutside:ablation_wall_outside:300
  PeriodicMotion:periodic_motion:300 PeriodicReceding:periodic_receding:300 PeriodicDarcy:periodic_darcy:300
  PeriodicSharedFace:periodic_shared_face:300 MaterialFace:material_face:300
  RecedingWave:receding_wave:400 LinearDeform:linear_deform:300 SeamOrder:seam_order:900
  RemapWallOutside:remap_wall_outside:300
  BenchDtLadderT1:bench_dt_ladder_t1:300 BenchDtLadderT2:bench_dt_ladder_t2:300 BenchDtLadderT3:bench_dt_ladder_t3:300
  DarcyTrbdf2Fallback:darcy_trbdf2_fallback:900 DarcyTrbdf2Groups:darcy_trbdf2_groups:300
  BenchBaumAtreyaTrbdf2:bench_baum_atreya_trbdf2:300 DarcyMassBalance1dTrbdf2:darcy_mass_balance_1d_trbdf2:300
  DarcyTrbdf2MovingPw:darcy_trbdf2_moving_pw:300 DarcyTrbdf2MovingEta:darcy_trbdf2_moving_eta:300
  DarcyTrbdf2StepJump:darcy_trbdf2_step_jump:900 PeriodicDarcyTrbdf2:periodic_darcy_trbdf2:300
  AblationRemapUniformTrbdf2:ablation_remap_uniform_trbdf2:300
  AblationRecedingFrontTrbdf2:ablation_receding_front_trbdf2:300 AblationCoupled307Trbdf2:ablation_coupled307_trbdf2:300
  DarcyTrbdf2Uniform:darcy_trbdf2_uniform:300 DarcyTrbdf2Pricing:darcy_trbdf2_pricing:300
  DarcyTrbdf2Blocks:darcy_trbdf2_blocks:300 DarcyTrbdf2Restart:darcy_trbdf2_restart:300
  DarcyTrbdf2Restart307Moving:darcy_trbdf2_restart307_moving:300
  Darcy0dTrbdf2:darcy_0d_trbdf2:300 BenchPressureTransientTrbdf2:bench_pressure_transient_trbdf2:300
  BenchTranspirationTrbdf2:bench_transpiration_trbdf2:300 BenchSharpFrontTrbdf2:bench_sharp_front_trbdf2:300 DarcyAtc2ChemistryOffTrbdf2:darcy_atc2_chemistry_off_trbdf2:300)
# fuss_add_physics_gate(NAME GATE TIMEOUT [options]): Gate_<NAME> runs the gate GATE of run_physics_gates.sh
function(fuss_add_physics_gate NAME GATE TIMEOUT)
  fuss_add_gate(Gate_${NAME} ${TIMEOUT} "gate;physics;verification"
                bash ${CMAKE_CURRENT_SOURCE_DIR}/run_physics_gates.sh -b $<TARGET_FILE:${solver}>
                -w ${_GATES}/Gate_${NAME} -c ${GATE} ${ARGN})
endfunction()
foreach(_g IN LISTS _PHYSICS_GATES)
  string(REPLACE ":" ";" _g "${_g}")
  list(GET _g 0 _name)
  list(GET _g 1 _gate)
  list(GET _g 2 _timeout)
  fuss_add_physics_gate(${_name} ${_gate} ${_timeout})
endforeach()
# receding with its .slow grids N160/N320 (-a; 1055.9 s and 1064.8 s alone, 1 thread)
fuss_add_physics_gate(RecedingAll receding 5400 -a)
# the cross-thread leg of pyrolysis (energy_audit at 1 and FUSS_GATE_THREADS threads, byte for byte)
set_tests_properties(Gate_Pyrolysis PROPERTIES PROCESSORS ${FUSS_GATE_THREADS})
# the cross-thread leg of the tr-bdf2 fallback gate (1 and FUSS_GATE_THREADS threads, byte for byte)
set_tests_properties(Gate_DarcyTrbdf2Fallback PROPERTIES PROCESSORS ${FUSS_GATE_THREADS})

# The other gate scripts, 1 thread; TIMEOUT as above (local-disk walls of 2026-11-26: restart 27 s, guard demos 16 s,
# determinism 21 s; the MPI gates on the build server, 2026-11-27, alone and beside other tests: Gate_MPI 161-173 s, Gate_RestartMPI
# 1.9-2.5 s, Gate_GuardDemosMPI 110-138 s (67 s on a lab workstation), Gate_RuntimeIniMPI 6.5-7.5 s). Gate_GuardDemosMPI 1300 s:
# 5 x its walls of 2026-12-30 with the default writer, which it keeps and which since ORION 2.3 syncs every output
# file (alone 174.8 s; one at a time beside other tests 248.35 s), rounded up to the next 100 s. Gate_MPI 1500 s, also
# on the default writer: 5 x the larger of two walls of 2026-12-30 alone (work folders on a local disk: 293.5 s and
# 239.6 s), rounded up to the next 100 s. The runtime-input gates take
# 8 x their per-run bound (300 s, 900 s on N > 1 ranks) plus a margin, so that the script reports a hung run itself.
# ctest_requires.sh turns a missing requirement into a skip (77): Intel MPI for the
# MPI gates, the build's own compiler (its version: gfortran reads only its own .mod files), CMakePresets.json
set(_REQ bash ${CMAKE_CURRENT_SOURCE_DIR}/ctest_requires.sh)
set(_FC "fc=${CMAKE_Fortran_COMPILER}")
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  set(_FC "fc=${CMAKE_Fortran_COMPILER}:${CMAKE_Fortran_COMPILER_VERSION}")
endif()
# a run split in two halves with a restart between reproduces the continuous run (run_restart_gate.sh)
fuss_add_gate(Gate_Restart 300 "gate;implementation;verification"
              bash ${CMAKE_CURRENT_SOURCE_DIR}/run_restart_gate.sh -b $<TARGET_FILE:${solver}> -w ${_GATES}/Gate_Restart)
# every set-up refusal stops the configuration it is meant to reject, with its text and exit code 1
fuss_add_gate(Gate_GuardDemos 300 "gate;implementation;verification"
              bash ${CMAKE_CURRENT_SOURCE_DIR}/run_guard_demos.sh -b $<TARGET_FILE:${solver}> -w ${_GATES}/Gate_GuardDemos)
# input.ini read again during the run: only the runtime-mutable keys apply (each run bounded at 300 s)
fuss_add_gate(Gate_RuntimeIni 3000 "gate;implementation;verification"
              bash ${CMAKE_CURRENT_SOURCE_DIR}/run_runtime_ini_gate.sh -b $<TARGET_FILE:${solver}> -w ${_GATES}/Gate_RuntimeIni)
# the per-stage hook is checked at compile time, against this tree's modules
fuss_add_gate(Gate_HookInterface 300 "gate;implementation;verification"
              ${_REQ} ${_FC} -- bash ${CMAKE_CURRENT_SOURCE_DIR}/run_hook_interface_check.sh)
set_property(TEST Gate_HookInterface APPEND PROPERTY ENVIRONMENT
             "FC=${CMAKE_Fortran_COMPILER}" "FUSS_MODULE_DIR=${CMAKE_Fortran_MODULE_DIRECTORY}")
# MORPH (MORPH_PATH of this tree) depends on no FUSS module, stops nowhere, compiles -Wall clean; its unit programs give
# the same output at 1 and 8 threads (MORPH's own script). TIMEOUT 900 s: it compiles the library with -Wall and each of
# its 22 unit programs with the library's sources, and runs each program at 1 and at 8 threads. Measured on a 24-core
# machine: alone 260.90 s (load 11.04 to 8.52), through ctest alone 260.35 s (7.36 to 6.25), in a run of the whole gate
# tier 259.79 s (20 to 22 processes busy); on a 48-core machine: alone 311.29 s (26.95 to 29.69), through ctest alone a
# stop at the 300 s it had (32.40 to 31.73), in a run of the whole tier a stop at 300 s (the tier's load 35.0 at its
# start, 34.6 at its end)
fuss_add_gate(Gate_MorphGuards 900 "gate;implementation;verification"
              ${_REQ} ${_FC} -- bash ${CMAKE_CURRENT_SOURCE_DIR}/run_morph_guards.sh)
set_property(TEST Gate_MorphGuards APPEND PROPERTY ENVIRONMENT "FC=${CMAKE_Fortran_COMPILER}" "MORPH_PATH=${MORPH_PATH}")
set_tests_properties(Gate_MorphGuards PROPERTIES PROCESSORS 8)
# every point-to-point MPI call of src/ carries a distinct named tag constant (static)
fuss_add_gate(Gate_MPITags 300 "gate;implementation;verification"
              python3 -I ${CMAKE_CURRENT_SOURCE_DIR}/check_mpi_tags.py --dir ${CMAKE_SOURCE_DIR}/src)
# this tree was configured as its preset of CMakePresets.json says (mpi with USE_MPI, else default); skip without one
fuss_add_gate(Gate_BuildConfig 300 "gate;implementation;verification"
              ${_REQ} file=${CMAKE_SOURCE_DIR}/CMakePresets.json --
              bash ${CMAKE_CURRENT_SOURCE_DIR}/check_build_config.sh --preset ${_FUSS_PRESET})

# The cross-thread section of run_determinism_gate.sh (-X): three cases at 1 and FUSS_GATE_THREADS threads, field.tec
# byte for byte, in the work folder only. Not registered: its two full passes and run_init_sweep.sh, which run every case
# in place through run_regression.sh (they replace the OUTPUT/ and bin/ folders of the cases in the source tree), and
# the init sweep also builds twice into bin/ of the source tree (docs/development/testing.md)
fuss_add_gate(Gate_Determinism 300 "gate;implementation;verification"
              bash ${CMAKE_CURRENT_SOURCE_DIR}/run_determinism_gate.sh -X -b $<TARGET_FILE:${solver}>
              -w ${_GATES}/Gate_Determinism)
set_tests_properties(Gate_Determinism PROPERTIES PROCESSORS ${FUSS_GATE_THREADS})

# MPI gates (mpi-gate, not needs-mpi: CI's MPI job runs Open MPI, these launch Intel MPI's $I_MPI_ROOT/bin/mpirun and
# skip without it). The forms and rank counts of the records: run_mpi_gate.sh (up to 4 ranks), the restart of the
# 4-block receding slab on 4 ranks, the guard demos on 2, the runtime input on 4, the memory gate on 1 and 8
if (USE_MPI)
  fuss_add_gate(Gate_MPI 1500 "gate;mpi-gate;verification"
                ${_REQ} impi -- bash ${CMAKE_CURRENT_SOURCE_DIR}/run_mpi_gate.sh -b $<TARGET_FILE:${solver}>
                -w ${_GATES}/Gate_MPI)
  fuss_add_gate(Gate_RestartMPI 300 "gate;mpi-gate;verification"
                ${_REQ} impi -- bash ${CMAKE_CURRENT_SOURCE_DIR}/run_restart_gate.sh -b $<TARGET_FILE:${solver}>
                -w ${_GATES}/Gate_RestartMPI -m 4 -c test/moving-mesh/receding_4blk:200)
  fuss_add_gate(Gate_GuardDemosMPI 1300 "gate;mpi-gate;verification"
                ${_REQ} impi -- bash ${CMAKE_CURRENT_SOURCE_DIR}/run_guard_demos.sh -b $<TARGET_FILE:${solver}>
                -w ${_GATES}/Gate_GuardDemosMPI -m 2)
  fuss_add_gate(Gate_RuntimeIniMPI 7800 "gate;mpi-gate;verification"
                ${_REQ} impi -- bash ${CMAKE_CURRENT_SOURCE_DIR}/run_runtime_ini_gate.sh -b $<TARGET_FILE:${solver}>
                -w ${_GATES}/Gate_RuntimeIniMPI -m 4)
  # the peak memory of every rank against the array model (test/tools/memmodel.py, test/memory-bounds.txt):
  # four generated cases and their floor twins at 1 and 8 ranks, then their 8-rank outputs against the 1-rank ones
  fuss_add_gate(Gate_Memory 1800 "gate;mpi-gate;verification"
                ${_REQ} impi -- bash ${CMAKE_CURRENT_SOURCE_DIR}/run_memory_gate.sh -b $<TARGET_FILE:${solver}>
                -w ${_GATES}/Gate_Memory -M ${MORPH_PATH})
  set_tests_properties(Gate_Memory PROPERTIES PROCESSORS 8)
  set_tests_properties(Gate_MPI Gate_RestartMPI Gate_RuntimeIniMPI PROPERTIES PROCESSORS 4)
  set_tests_properties(Gate_GuardDemosMPI PROPERTIES PROCESSORS 2)
endif()
