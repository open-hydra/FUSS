module FUSS_Config_Types_m
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use FUSS_Parameters_m

  implicit none
  private

  !! ------------------------------------------------------
  !! Simulation Parameters --------------------------------
  !! ------------------------------------------------------
  type :: simulation_parameters_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    logical   :: newrun           ! New run (false = restart)
    real(R8)  :: res_threshold    ! Stop below this residual
    real(R8)  :: time_threshold   ! Stop at this time
    integer   :: iter_threshold   ! Stop after this many iterations
    ! Useful variables
    integer         :: iter_general     ! Number of iteration - including all MG levels
    integer         :: iter_from_call
    real(R8)        :: time_from_call
    real(R8), allocatable :: residuotot
    real(R8)        :: res_reference = 0.d0    ! Residual of the first iteration of the run (grid level): the unit of res-threshold
    logical         :: res_restored = .false.  ! res_reference read with the restart solution: its first iteration keeps it
    integer         :: nthreads         ! Number of threads for simulation
    integer         :: TODO             ! Decide solve and/or postprocess
    logical         :: HYDRA_time_accurate = .false.
    logical         :: HYDRA_postprocess   = .false.
    logical         :: HYDRA_MG = .false.
    logical         :: HYDRA_FAS = .false.  ! hydra's coupled FAS cycle ([HYDRA-Multigrid] cycle)
  end type simulation_parameters_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Input-Output -----------------------------------------
  !! ------------------------------------------------------
  !> What a solution file says about the run that wrote it, read back by a restart (Read_vtk_tec): the kind of the
  !> run, the global iteration count and the counters that decide the next iteration of the run (see
  !> restart_counter_names in IO_Solution)
  type :: restart_counters_t
    logical  :: time_found = .true.     ! the solution holds a time (vtk TIME, Tecplot SOLUTIONTIME)
    logical  :: steady     = .false.    ! the solution is that of a steady run (negative time, or Tecplot STRANDID = 0)
    logical  :: found      = .false.    ! the solution holds the first four counters below (the solutions written before the
                                        ! residual reference was stored hold only those)
    logical  :: resumed    = .false.    ! the counters are applied (same kind of run): Wrap_Setup
    integer  :: cycle      = 0          ! global iteration count of the run that wrote it (CYCLE)
    integer  :: iteration  = 0          ! FUSS_ITERATION: iteration count of the written level (domain%iter)
    integer  :: output_number = 0       ! FUSS_OUTPUT_NUMBER: number of the last numbered output
    integer  :: grid_level = 1          ! FUSS_GRID_LEVEL: level being computed
    real(R8) :: last_output_time = 0.d0 ! FUSS_LAST_OUTPUT_TIME: time of the last time-based output
    real(R8) :: res_reference = 0.d0    ! FUSS_RES_REFERENCE: residual of the first iteration of the grid level
    logical  :: res_found = .false.     ! the solution holds it
  end type restart_counters_t

  type :: io_t
    character(len=llen)  :: warning_message
    character(len=llen)  :: error_message
    character(len=llen)  :: description
    ! USER-DEFINED INPUTS
    integer              :: sol_diter, res_diter   ! iteration interval to save the solution
    real(R8)             :: sol_dtime              ! time interval to save the solution
    logical              :: sol_overwrite      ! switch to overwrite the solution
    character(len=llen)  :: sol_format, ic_format   ! solution format (native,tecplot,vtk) and formatting (ascii,raw)
    integer              :: shell_diter  ! Shell update
    integer              :: ini_diter    ! input.ini update
    character(len=llen)  :: decomposition_map ! File of INPUT/ with the MPI rank of every block (none: balanced by cell count)
    character(len=llen)  :: ini_error    ! input.ini read again with an error: warn (the reading not taken) or stop
    integer              :: timer_diter  ! Wall-clock timing report (0 = off)
    character(len=llen)  :: atomic_output  ! How the output files are written: true, nosync or false (Lib_AtomicFile of ORION)
    ! Useful variables
    character(len=llen)  :: nameinit    ! Initial file name
    character(len=llen)  :: namesource  ! Source term file name
    logical              :: write_thermo, write_transport, write_composition
    character(len=hlen)  :: Ovarnames, ORANSname
    integer              :: Onvar
    real(R8)             :: IOtime
    logical              :: write_wall
    character(len=hlen)  :: Owallnames
    integer              :: Onwall
    integer              :: unitRES             ! Residuals file unit
    character(len=llen)  :: unitRES_format      ! Format for residual_history_file
    integer              :: output_number = 0   ! Number of the last numbered output (field<n>); restored by a restart
    type(restart_counters_t) :: restart         ! What the solution that a restart reads says about its run
  end type io_t

  type :: io_probes_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    real(R8)            :: dtime
    integer             :: diter
    character(len=clen) :: file                ! probe name, the registry's target
    character(len=llen) :: path                ! OUTPUT/<name>.txt, set by Setup_Probes
    character(len=hlen) :: varnames
    integer             :: iloc(4)
    real(R8)            :: loc(3)
    ! Useful variables
    ! ...
  end type io_probes_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------
  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!! NUMERICAL SCHEME !!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !! ------------------------------------------------------
  !! Time Scheme ------------------------------------------
  !! ------------------------------------------------------
  type :: time_scheme_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    character(len=llen) :: solver_type      ! Solver type (explicit/implicit)
    real(R8)            :: vnn              ! Diffusion number (von Neumann)
    integer             :: rampa_vnn_iter   ! Iterations of the vnn ramp
    logical             :: time_accurate    ! Time-accurate (global dt) run
    integer             :: n_RK
    character(len=llen) :: integration_variables ! Integration variables (cons/prim)
    ! Useful variables
    ! ...
  end type time_scheme_t

  type :: space_scheme_t
    character(len=llen) :: diffusive_metric                ! Face metric of the diffusive fluxes (stencil/mean)
    logical             :: stencil_metric = .true.         ! diffusive_metric == stencil, fixed at set-up
  end type space_scheme_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Implicit residual smoothing --------------------------
  !! ------------------------------------------------------
  type irs_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DRFINED INPUTS
    real(R8)  :: beta
    ! Useful variables
    logical   :: enabled
    logical   :: at_setup = .false.   ! IRS on at setup: only then are its arrays allocated
  end type irs_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Multigrid --------------------------------------------
  !! ------------------------------------------------------
  type :: multigrid_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    integer              :: MGL                ! Number of multigrid levels
    integer, allocatable :: iter_threshold(:)  ! Number of iterations for each level
    integer              :: prolongated_diter = 0  ! Level iterations between two prolongated writes (0: with every field write)
    character(len=llen)  :: cycle = 'none'     ! FAS cycle: none (grid sequencing), v, w
    integer              :: pre_iter  = 2      ! Smoothing iterations before the coarse-grid visit
    integer              :: post_iter = 1      ! Smoothing iterations after the correction
    integer              :: coarse_iter = 10   ! Iterations on the coarsest level of a cycle
    ! Useful variables
    integer, public :: MG_level    ! Current MG-level being solved
    logical, public :: change_MG   ! Logical variable to change MG-level
    integer, public :: prolongated_last = 0  ! Level iteration of the last prolongated write on the current level
  end type multigrid_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Mesh motion ------------------------------------------
  !! ------------------------------------------------------
  !> Configuration for the moving-mesh (ALE) path. The mesh update itself lives
  !> in the MORPH component; this only selects and parameterises the motion law.
  !>
  !> `law = static` is the default and is exactly inert: MORPH forces swept
  !> volumes to zero bitwise for cells that do not move, so a run with
  !> mesh-motion compiled in reproduces a non-moving run bit-for-bit.
  !>
  !> `prescribed` is the analytic test law used to verify the ALE/GCL machinery.
  !> It is a function of the REFERENCE node position and
  !> time, so every MPI rank computes identical node positions without
  !> communication, and a restart lands on exactly the same geometry.
  type :: mesh_motion_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    character(len=llen) :: law          ! static | prescribed | translation | nodeshift
    real(R8)            :: vel(3)       ! rigid translation velocity [m/s]
    real(R8)            :: amp(3)       ! displacement amplitude per coordinate [m]
    real(R8)            :: kx(3)        ! spatial wavenumbers [1/m]
    real(R8)            :: ky(3)
    real(R8)            :: kz(3)
    real(R8)            :: omega        ! temporal angular frequency [1/s]
    real(R8)            :: gcl_tol      ! max acceptable relative GCL residual
    logical             :: taper        ! taper motion to zero on the block boundary
    logical             :: skip_bc_metrics_refresh = .false.  ! TEST ONLY: keep the ghost metrics of the first step
    logical             :: remap_no_reconstruction = .false.  ! TEST ONLY: the remap's slopes 0 (first order)
    ! Useful variables
    logical             :: enabled      ! .true. unless law == 'static'
  end type mesh_motion_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! BC ---------------------------------------------------
  !! ------------------------------------------------------
  type :: io_bc_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    ! ...
    ! Useful variables
    logical, allocatable :: viscous_flag(:,:)
    logical, allocatable :: coupling_flag(:,:)
  end type io_bc_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!! OTHER TYPES !!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !! ------------------------------------------------------
  !! Properties Table -------------------------------------
  !! ------------------------------------------------------
  type :: table_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    ! ...
    ! Useful variables
    integer                               :: n
    integer                               :: Tmin, Tmax   ! First and last temperature of the tables [K]
    character(len=clen), allocatable      :: name(:)
    real(R8), dimension(:,:), allocatable :: cp, rho, kappa, h
    logical, dimension(:), allocatable    :: h_monotone   ! Energy column non-decreasing in T (co_T bisects it)
  end type table_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Pyrolysis ----------------------------------------------
  !! ------------------------------------------------------
  !> One reaction of the flattened reaction list (material-major, phase-major,
  !> reaction-minor): d chi/dt = A T^b exp(-E/(R T)) (1 - chi)^m above T_thr.
  type, public :: pyro_reaction_t
    integer  :: phase = 0          ! solid phase i of its material
    real(R8) :: F = 0.0d0          ! mass fraction of the phase converted by this reaction
    real(R8) :: A = 0.0d0          ! pre-exponential factor [1/s]
    real(R8) :: E = 0.0d0          ! activation energy [J/mol]
    real(R8) :: m = 0.0d0          ! reaction order
    real(R8) :: b = 0.0d0          ! temperature exponent (PATO's n)
    real(R8) :: T_thr = 0.0d0      ! threshold temperature [K]
    real(R8) :: h_reac = 0.0d0     ! PATO's h[i][j]: parsed, not used (second closure only)
    real(R8) :: eps_rho_F = 0.0d0  ! eps_i0 rho_i0 F [kg/m3]: sub-phase mass per unit chi
    real(R8) :: w = 0.0d0          ! eps_rho_F / (rho_v - rho_c): weight of (1 - chi) in tau
  end type pyro_reaction_t

  !> Per-material data: the constants of pyrolysis.dat and the 1 K tables of
  !> virgin.dat, char.dat and gas.dat (array bounds = integer temperature).
  type, public :: pyro_material_t
    character(len=clen) :: name = ''
    integer  :: nphase = 0
    real(R8), allocatable :: rho_I(:), eps_I(:)      ! intrinsic density and volume fraction per phase
    integer,  allocatable :: nreac_phase(:)
    real(R8) :: eps_g_v = 0.0d0, eps_g_c = 0.0d0     ! virgin and char gas porosity
    real(R8) :: rho_v = 0.0d0, rho_c = 0.0d0         ! sum eps_I rho_I, and that minus sum eps_I rho_I F
    integer  :: nsub = 0                             ! reactions of this material
    logical  :: hbar_guard = .false.                 ! rho_v = rho_c: tau == 1, the weights are undefined
    integer  :: Tlo_s = 0, Thi_s = 0                 ! virgin/char table rows [K]
    real(R8), allocatable :: cp_v(:), h_v(:), k_v(:), em_v(:), ab_v(:)
    real(R8), allocatable :: cp_c(:), h_c(:), k_c(:), em_c(:), ab_c(:)
    integer  :: Np = 0, Tlo_g = 0, Thi_g = 0         ! gas table: p-levels and rows [K]
    real(R8), allocatable :: p_lev(:)                ! ascending
    real(R8), allocatable :: W_g(:,:), h_g(:,:), mu_g(:,:)   ! (T, p-level)
    integer  :: T_brk_lo = 0, T_brk_hi = 0           ! Newton bracket [K]
    ! Darcy closure: permeability tensors in the mesh
    ! frame [m2], virgin and char, blended per cell by tau; optional keys of
    ! pyrolysis.dat (K_v, K_c: 9 components each), required under type 2.
    ! B_v, B_c: Klinkenberg tensors [m2/s] of thesis eq. 3.15, optional, 0.
    logical  :: has_K = .false., has_B = .false.
    real(R8) :: Kp_v(3,3) = 0.0d0, Kp_c(3,3) = 0.0d0
    real(R8) :: Bp_v(3,3) = 0.0d0, Bp_c(3,3) = 0.0d0
  end type pyro_material_t

  type, public :: pyrolysis_t
    character(len=llen) :: warning_message = 'none'
    character(len=llen) :: error_message = 'none'
    character(len=llen) :: description = 'none'
    ! USER-DEFINED INPUTS ([FUSS-Pyrolysis])
    character(len=llen) :: gas_closure = 'type1'
    character(len=llen) :: outflow_direction = 'none'
    real(R8)            :: p_gas = 101325.0d0
    logical             :: hbar_guard_report = .false.
    ! Useful variables
    logical  :: enabled = .false.                    ! <=> the section is present (Scan_Ini); docgen never sets it
    integer  :: nmat = 0, nsub = 0                   ! materials; reactions over all materials
    integer, allocatable :: mat_nsub(:)              ! reactions per material
    integer, allocatable :: mat_sub_offset(:)        ! (0:nmat): reactions of material m are offset(m-1)+1 .. offset(m)
    type(pyro_reaction_t), allocatable :: reac(:)    ! (1:nsub) flattened list
    type(pyro_material_t), allocatable :: mat(:)     ! (1:nmat)
    integer  :: out_dir = 0, out_sign = 0            ! outflow direction (1..3) and sign, from outflow-direction
  end type pyrolysis_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Darcy pressure equation -------------------------------
  !! ------------------------------------------------------
  !> [FUSS-Darcy]: the gas momentum closure of gas-closure = type2.
  !> Every key is immutable mid-run. The section is read only
  !> under type 2; its presence with another closure is refused at setup.
  type, public :: darcy_t
    character(len=llen) :: warning_message = 'none'
    character(len=llen) :: error_message = 'none'
    character(len=llen) :: description = 'none'
    ! USER-DEFINED INPUTS
    character(len=llen) :: solver = 'tridiag'        ! tridiag | pseudo
    real(R8) :: tol = 1.0d-8                         ! mass-residual stop test, relative to R_ref
    integer  :: max_iter = 100000                    ! sweep cap per material step -> the run stops (exit code 1)
    real(R8) :: p_ref = 101325.0d0                   ! scale of the reported per-sweep change
    real(R8) :: p_init = 101325.0d0                  ! uniform p_pg on newrun [Pa]
    real(R8) :: p_wall = 101325.0d0                  ! Dirichlet value on open faces without their own p_w [Pa]
    character(len=llen) :: open_bc_types = '303 305 306 103'   ! BC codes whose faces are open to the gas
    logical  :: quasi_steady = .false.               ! drop the storage term d(eta p)/dt
    logical  :: klinkenberg = .false.                ! K_eff = K + (mu/p) B
    real(R8) :: pseudo_vnn = 0.5d0                   ! damping of the Jacobi (pseudo) sweep, (0, 1]
    logical  :: axes_follow_grid = .false.           ! placeholder: false only
    real(R8) :: pi_source = 0.0d0                    ! TEST ONLY: constant pi_tot [kg/m3/s]
    character(len=llen) :: time_scheme = 'backward-euler'   ! backward-euler | tr-bdf2
    ! Useful variables
    logical  :: enabled = .false.                    ! gas-closure = type2 (Assign_Setup)
    logical  :: trbdf2 = .false.                     ! the scheme run: tr-bdf2 and not quasi-steady (FUSS_setup)
    logical  :: section_present = .false.            ! [FUSS-Darcy] in input.ini (Scan_Ini)
    integer  :: n_open = 0                           ! parsed open-bc-types
    integer  :: open_codes(8) = 0
    integer, allocatable :: blk_dir(:)               ! per block: sweep direction 1..3 (tridiag), 0 = pseudo
  end type darcy_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------
  !> [FUSS-Ablation]: the ablating wall BC 306.
  !> Every key is immutable mid-run. The per-face parameters (lambda, T_inf,
  !> the B' table and the env table) come from bc.txt, not from here.
  type, public :: ablation_t
    character(len=llen) :: warning_message = 'none'
    character(len=llen) :: error_message = 'none'
    character(len=llen) :: description = 'none'
    ! USER-DEFINED INPUTS
    real(R8) :: seb_tol = 1.0d-8                     ! surface-balance Newton/Picard stop test
    integer  :: seb_max_iter = 50                    ! iteration cap -> the run stops (exit code 1)
    logical  :: no_char = .false.                    ! TEST ONLY: B'_ch = mdot_ch = 0
    character(len=llen) :: bprime_out_of_range = 'clamp'   ! clamp | abort
    real(R8) :: min_thickness = 0.0d0                ! law = nodeshift: thinnest receding line [m]; 0 = min(10 x smallest cell, line/2)
    real(R8) :: sdot_override = -1.0d0               ! TEST ONLY: every 306 face's recession rate [m/s]; < 0 = off
    logical  :: dump_interface_flux = .false.        ! TEST ONLY: OUTPUT/<prefix>interface-flux.txt
    logical  :: perturb_interface_node = .false.     ! TEST ONLY: move one shared 101 node by 1e-12 m at step 2
    character(len=llen) :: coupled_env_file = 'none' ! TEST ONLY: a 307 face reads env_now from INPUT/<this>; none = hydra
    integer  :: smoothing_width = 5                  ! nodes of the wall smoothing stencil (thesis Eq. 5.1); odd, 1 = off
    ! Useful variables
    logical  :: enabled = .false.                    ! at least one 306 or 307 face (Read_BCfile)
    integer  :: n_faces = 0                          ! number of 306 and 307 faces of the finest grid
    integer  :: n_coupled = 0                        ! of which 307
    ! material the receding 306 faces swept out since the start of this run
    ! (the pyrolysis remap; energy-budget.txt columns E_abl M_abl G_abl): abl(:, b)
    ! = block b's E_abl, M_abl, G_abl, added in block order by Write_Energy_Budget
    real(R8), allocatable :: abl(:,:)
  end type ablation_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  type(simulation_parameters_t), public :: obj_sim_param
  type(io_t), public                    :: obj_io
  ! The value of atomic-output when input.ini does not give it: a program that runs FUSS (hydra) sets it before the set-up
  character(len=8), public              :: FUSS_atomic_default = 'true'
  type(io_probes_t), allocatable, public:: obj_io_probes(:)
  type(io_bc_t), public                 :: obj_io_bc
  type(time_scheme_t), public           :: obj_time_scheme
  type(space_scheme_t), public          :: obj_space_scheme
  type(irs_t), public                   :: obj_irs
  type(multigrid_t), public             :: obj_multigrid
  type(mesh_motion_t), public           :: obj_mesh_motion
  type(table_t), public                 :: obj_table
  type(pyrolysis_t), public             :: obj_pyrolysis
  type(darcy_t), public                 :: obj_darcy
  type(ablation_t), public              :: obj_ablation
  !! ------------------------------------------------------
  !! ------------------------------------------------------

end module FUSS_Config_Types_m