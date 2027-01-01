module FUSS_Advanced_Types_m
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use FUSS_Base_Types_m
  use FUSS_Parameters_m
  use FUSS_Series_Data_m
  use Lib_ORION_Data

  implicit none

  !! ------------------------------------------------------
  !! ------------------------------------------------------
  !! FUNDAMENTAL TYPES
  !> Stencil face metric (Lib_Stencil_Metrics) of the interior faces of one block: Mf(i,j,k) is the face between cell
  !> (i,j,k) and the next one along the direction
  type :: face_metric_type
    type(FUSS_tensor_3D_type), allocatable :: Mf(:,:,:)
  end type face_metric_type

  !> Stencil face metrics of the boundary faces of one block face (Lib_Stencil_Metrics), indexed by the two tangential
  !> cell indices (Face_Tangential), allocated only on the block faces that have walls (wM, wset) or connections
  !> that the record owns (cM): a thin 2-D block has two k faces of null records per cell, which carry nothing here.
  !> wM(:,:,v,t1,t2): metric of the wall gradient, variant 1 with the ghost cells (flux), 2 one-sided inside the block
  !> (ghost fill, wall output); cM: metric of a block connection
  type :: boundary_metric_type
    real(R8), allocatable :: wM(:,:,:,:,:)
    logical,  allocatable :: wset(:,:)
    real(R8), allocatable :: cM(:,:,:,:)
  end type boundary_metric_type

  type :: block_type
    integer                                :: dim(3)           ! Number of cells in i-j-k (ghost not included)
    real(R8), allocatable                  :: vol(:,:,:)       ! Cell volume
    ! Moving-mesh (ALE) bookkeeping, allocated only when mesh motion is active.
    ! vol_old is the volume at the previous step; dV_swept(f,i,j,k) is the volume
    ! swept by face f of that cell over the step, signed positive outward.
    ! The discrete GCL guarantees vol - vol_old == sum_f dV_swept per cell.
    real(R8), allocatable                  :: vol_old(:,:,:)   ! Cell volume at step n
    real(R8), allocatable                  :: dV_swept(:,:,:,:)! (6,i,j,k) swept volumes
    type(FUSS_vector_3D_type), allocatable :: node(:,:,:)      ! Mesh grid points (including ghost)
    type(FUSS_vector_3D_type), allocatable :: node_disp(:,:,:) ! law = nodeshift: this step's displacement of the receding
                                                               ! face's nodes (Compute_Node_Recession; zero elsewhere)
    type(FUSS_tensor_3D_type), allocatable :: M(:,:,:)         ! Metric transformation tensor
    type(FUSS_vector_3D_type), allocatable :: dl(:,:,:)        ! Average cell length (in i/j/k direction). eg: dl%c(1) is sqrt(dx**2+dy**2+dz**2) of the cell in the i direction
    type(FUSS_d_metrics_type)              :: dir(3)           ! Direction object. Contains: i-faces, j-faces, k-faces; eg: dir(1)%face(i,j,k)%n
    type(face_metric_type)                 :: fm(3)            ! Stencil face metrics of the interior faces of the three directions
    type(boundary_metric_type)             :: bm(6)            ! Stencil face metrics of the walls and connections of the six block faces
  end type block_type

  type :: bc_type
    integer                    :: i, j, k, b, f                             ! ijk coordinates, block and face in which the boundary element is located
    integer                    :: type                                      ! BC type (1,9)
    integer                    :: bs, is, js, ks, fs, d11, d12, d21, d22    ! BC 1 (connection) specifications
    integer                    :: rec = 0                                   ! the record's number in bc.txt (its messages)
  end type bc_type

  !> The values of a record that only the ranks working on its face read or write: one row per such record
  !> (domain%bcv, the row bc%val). A rank holds the rows of the records of its own blocks and of the connections (101)
  !> whose source block is its own (it fills their ghost stencil and sends it, and it leaves the other cell's share of
  !> the face's flux there); every other record has row 0 there, outside the table (keep_own_values). With one
  !> rank every record has a row.
  type :: bc_val_type
    type(FUSS_tensor_3D_type)  :: Mg1                                       ! Metric tensor of the first ghost cell
    ! The reals default to 0: a stencil or a flux that no branch filled reads 0,
    ! not whatever the heap held (BC 303's never-assigned qw was such a read).
    real(R8)                   :: Tg(6) = 0d0, matIDg = 0d0                 ! Ghost cell primitive stencil
    real(R8)                   :: ext_flux = 0d0                            ! Multi-Solver Coupling
    ! Tw_face: the wall temperature the face's BC routine computed in the
    ! current RK stage (BC_Fluxes, 301-307), read by the gas-enthalpy flux of
    ! an open face (type 2) and of the outflow face (type 1); -1 where no wall
    ! BC sets it, a coupled face (103) included: the cell value is used there.
    real(R8)                   :: Tw_face = -1d0
    ! One flux per connection face (101): the share of this cell (heat into the cell, W) that the record computing
    ! the face (bc%owner) leaves in it
    real(R8)                   :: Fc = 0d0
  end type bc_val_type
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! ------------------------------------------------------
  ! SOLID EXTENSIONS
  type, extends(block_type) :: FUSS_block_type
    real(R8), dimension(:,:,:), allocatable :: T, TO           ! Primitive variables at time n and n-1
    real(R8), dimension(:,:,:), allocatable :: R               ! Residuals
    real(R8), dimension(:,:,:), allocatable :: RS1, RS2        ! Implicit smoothing residuals (temporary storage)
    real(R8), dimension(:,:,:), allocatable :: dtlocal         ! Local time step
    real(R8), dimension(:,:,:), allocatable :: qvol            ! Volumetric source term
    real(R8), dimension(:,:,:), allocatable :: matID           ! ID of material for each cell
    ! Pyrolysis state and caches, allocated through the
    ! field list only when [FUSS-Pyrolysis] is present: chi(1:nsub, cells) is
    ! the component-first reaction advancement (ghost layers allocated and
    ! mirrored at wall faces, unread in phase 2), chiO its start-of-step copy,
    ! dchi the stage increment; rho_s/k_s/cp_s are the solid caches refreshed
    ! after every (T, chi) update; mdot_pg is the gas mass flux through the
    ! cell's downstream face along the outflow direction.
    real(R8), dimension(:,:,:,:), allocatable :: chi, chiO, dchi
    real(R8), dimension(:,:,:),   allocatable :: rho_s, k_s, cp_s, mdot_pg
    ! Darcy closure, field-list rows allocated only
    ! under gas-closure = type2: p_pg the gas pressure (ghost layers, the
    ! restart/output field), p_pgO its start-of-step copy, p_new the sweep
    ! scratch, eta_pg / eta_prev the lagged equation-of-state storage
    ! coefficient eps_pg W/(R T) of this and the previous step, eta_st /
    ! eta_stO the coefficient of the STORED gas at the end / start of the step
    ! (G = eta_st p_pg, a state of the scheme), gam_pg the lagged
    ! face-coefficient tensor Gamma = rho_g K / mu (9 components), pi_pg the
    ! gas production used by the solve, u_pg the cell gas velocity written for
    ! output, T_prev the temperature at step n-1 from which the solve
    ! extrapolates its production rate to mid-step. eta_prev, eta_st and
    ! T_prev are restarted.
    real(R8), dimension(:,:,:),   allocatable :: p_pg, p_pgO, p_new, eta_pg, eta_prev, eta_st, eta_stO, pi_pg, T_prev
    ! time-scheme = tr-bdf2: p^(n-1), eta_st^(n-1) and the previous step's dt, the history of the stage
    ! predictions (allocated only then: field list)
    real(R8), dimension(:,:,:),   allocatable :: p_prev, eta_st_prev, dt_prev
    real(R8), dimension(:,:,:,:), allocatable :: u_pg, gam_pg
    ! FAS multigrid (coarse levels, cycle /= none): forcing and the restricted state in h
    real(R8), dimension(:,:,:), allocatable :: fas_f           ! Volume-integrated forcing P_k
    real(R8), dimension(:,:,:), allocatable :: fas_h0          ! h of the restricted state w0
  end type FUSS_block_type

  !> The values of a wall record (301-305): one row per such record, in the order of the records (domain%bcw, the row
  !> bc%aux). Each wall type reads only its own subset: the default 0 makes a component a type does not set read as 0,
  !> not as whatever the allocation left there (-finit-derived does not reach allocatable arrays of this type).
  !> BCtime: the time table of a 301/302 record whose line names a file; it gives qw / Tw at the time of each stage
  type :: bc_wall_type
    real(R8) :: qw = 0d0, Tw = 0d0, hconv = 0d0, qrad = 0d0, Tref = 0d0, eps = 0d0
    type(time_series_type) :: BCtime
  end type bc_wall_type

  !> The values of a block connection (101; a periodic face 201 is one): one row per such record (domain%bcc, the row
  !> bc%aux). chig: the ghost chi stencil (nsub), allocated and zeroed under pyrolysis (Setup_BC), filled by
  !> Fill_Ghost_chi, read by Connection_Fluxes. q_if, qm_if, qh_if: TEST ONLY dump of the face, the conduction flux
  !> BC_Connection put into the residual and (type 2) the Darcy mass and enthalpy fluxes of the face, written to
  !> interface-flux.txt
  type :: bc_conn_type
    real(R8), allocatable :: chig(:)
    real(R8) :: q_if = 0d0, qm_if = 0d0, qh_if = 0d0
  end type bc_conn_type

  !> The donors of a chimera face (102; 104, a coupled wall whose donors are cells of the other solver): one row per
  !> such record (domain%bch, the row bc%aux). ni: the donors of the first and of the second ghost cell;
  !> donorID(c,1:4): the block and the cell of donor c; volume_fraction(c): its weight
  type :: bc_chim_type
    integer               :: ni(2) = 0
    integer, allocatable  :: donorID(:,:)
    real(R8), allocatable :: volume_fraction(:)
  end type bc_chim_type

  !> The values and the state of an ablating wall (306; 307, the coupled one): one row per such record (domain%bca,
  !> the row bc%aux)
  type :: bc_abl_type
    ! Ablating wall 306. Line 2 of bc.txt: lambda, T_inf
    ! and the two INPUT/ files (the B' table, registry index ibprime, 0 for
    ! none; the env table). The current env values are set once per step by
    ! Ablation_Update_Env (the env p_w goes into the record's pw); then the state of
    ! the last converged surface energy balance: T_w (also in bcv%Tw_face of the record, which
    ! the type-2 open-face gas enthalpy reads), the conduction flux, the
    ! recession rate, the char mass flux, B' = B'_pg + B'_ch, the recession,
    ! the blowing correction beta (the Picard start of the next solve) and the
    ! B'_pg of the last chem = 1 solve (the fractional-chem rule); seb(1:8) =
    ! conduction, convection, pyrolysis-gas advection, char advection,
    ! alpha q_rad, eps sigma T_inf^4, -eps sigma T_w^4, residual F (seb.txt).
    real(R8) :: lambda = 0d0, Tinf = 0d0, rhoeUeCH0 = 0d0, hr = 0d0, qrad_env = 0d0, hconv_env = 0d0, &
                Tedge = 0d0, chem = 0d0
    real(R8) :: Tw_prev = 0d0, qw_last = 0d0, sdot = 0d0, mdot_ch = 0d0, Bprime = 0d0, s_total = 0d0
    real(R8) :: seb(8) = 0d0, beta = 1d0, hw = 0d0, Bpg = 0d0, Bch = 0d0, Bpg_lag = 0d0
    integer  :: seb_iter = 0, ibprime = 0, nclamp(4) = 0
    type(time_table_t) :: env
    ! Coupled ablating wall 307: line 2 is the 103
    ! connectivity record, T_inf and the B' table (lambda = 0: the CFD's
    ! coefficient is already blown); env_now = p_w, rhoeUeCH, h_r, q_rad of
    ! the exchange, written by hydra before every FUSS step (standalone: by
    ! the TEST ONLY [FUSS-Ablation] coupled-env-file); p_w = 0 = never written
    real(R8) :: env_now(4) = 0d0
    ! time-scheme = tr-bdf2, a 307 face: its last two exchange values p_w, their times and how many it holds (the
    ! wall value of the step's middle state is taken from them; restarted with the face's state)
    real(R8) :: pwh(2) = 0d0, twh(2) = 0d0
    integer  :: nwh = 0
  end type bc_abl_type

  type, extends(bc_type) :: FUSS_bc_type
    ! The row of this record in the table of its code, 0 when the code has none and, after the partition, for a wall
    ! 301-305 or a connection this rank does not work on (keep_own_rows). The values that only the records of
    ! some codes use are kept in tables beside the records (FUSS_domain_type: bcw, bcc, bch, bca). The rows of
    ! the tables are numbered in one sequence, so that a row of one table is outside the bounds of every other one
    integer  :: aux = 0
    ! time-scheme = tr-bdf2: the row of an open face in the table of the step's wall values (domain%bctr), 0 for a
    ! record that is not an open face and in every other run
    integer  :: tro = 0
    ! Darcy closure: pw the Dirichlet gas pressure
    ! of an open face (the optional 4th real of a 303/305 line, else p-wall),
    ! mdot_pg / edot_pg the gas mass [kg/m2/s] and enthalpy [W/m2] fluxes
    ! leaving through the face (outward positive), set by the solver.
    real(R8) :: pw = 0d0, mdot_pg = 0d0, edot_pg = 0d0
    ! One flux per connection face (101): the record of the same face seen from the other block and whether this
    ! record computes the face (owner); the share it leaves in the other cell is that record's Fc (bc_val_type)
    integer  :: partner = 0
    logical  :: owner = .false.
    ! Periodic face (201: a connection 101 between two faces that are images of each other by a rigid motion): the
    ! index of its pair of faces in domain%per (Setup_Periodic), 0 for a block connection, -1 from the read of the BC
    ! file until Setup_Periodic. Every value of the record is that of a 101: only the positions of the cells of the
    ! other face are moved by the motion of the pair (the ghost nodes, the ghost centre and its neighbours)
    integer  :: per = 0
    ! The row of this record in the table of the values that only the ranks working on its face hold (domain%bcv), 0
    ! on a rank that does not (bc_val_type)
    integer  :: val = 0
  end type FUSS_bc_type

  !> time-scheme = tr-bdf2: the values of the pressure step of an open face (Darcy_Is_Open: 306, 307 and the codes of
  !> open-bc-types), one row per such record (domain%bctr, the row bc%tro), allocated only when the tr-bdf2 step runs
  !> (obj_darcy%trbdf2: time-scheme = tr-bdf2 without quasi-steady; Setup_BC), so that it costs no memory otherwise.
  !> The face's wall value and wall tensor of the step's three states n, gamma, n+1 (qst, gw) and its b-weighted
  !> inflow over the step [kg/s] (mbar). The allocation gives every row these default values. The step's values of a
  !> 101 record are in domain%bcaif, those of a 307 face (pwh, twh, nwh) in its row of the ablating walls' table
  type :: FUSS_bc_tr_type
    real(R8) :: qst(3) = 0d0, gw(9,3) = 0d0, mbar = 0d0
  end type FUSS_bc_tr_type

  !> A null face (type 0 in bc.txt: a face of a direction a 2-D mesh does not resolve) kept apart from the records:
  !> its block, cell and face. Its ghost cells are the mirror of the cell (the case default of the ghost fills,
  !> Ghost_Position), which reads nothing else
  type :: bc_null_type
    integer :: b = 0, i = 0, j = 0, k = 0, f = 0
  end type bc_null_type

  !> A pair of periodic faces (201): face f of block b takes as ghost cells the cells of face fs of block bs, moved by
  !> the rigid motion x -> R x + t that takes face fs onto face f (and the cells inside face fs onto the ghost cells
  !> of face f). Fitted by Setup_Periodic to the centres of the faces of the records and to the points half a cell
  !> across them; misfit is the largest distance of a fitted point from the image of its partner [m]
  type :: periodic_pair_type
    integer  :: b = 0, f = 0, bs = 0, fs = 0
    real(R8) :: R(3,3) = 0d0, t(3) = 0d0
    real(R8) :: misfit = 0d0, hmin = 0d0
  end type periodic_pair_type
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! ------------------------------------------------------
  ! COMPUOND TYPES
  type :: FUSS_domain_type
    real(R8)                                         :: time             ! Solution time
    real(R8)                                         :: dtglobal         ! Global dt for time accurate simulation
    integer                                          :: iter, itermax    ! Iteration number
    integer                                          :: mg_level = 1     ! Multigrid level of this domain (selects exchange schedules)
    integer                                          :: nb, nbound       ! Number of blocks, number of boundary faces
    logical                                          :: fas_forcing = .false.   ! Add fas_f to the residual (FAS coarse-level visit)
    integer, dimension(:,:), allocatable             :: n_bf             ! Number of bc elements per faces per block
    type(FUSS_block_type), dimension(:), allocatable :: blk              ! Allocatable block type
    type(FUSS_bc_type),    dimension(:), allocatable :: bc               ! Allocatable bc object
    ! The tables beside the records: the values that only the records of some codes use, one row per such record in
    ! the order of the records; bc%aux is the row of a record. nrow: the rows of each table, 1 the walls 301-305
    ! (bcw), 2 the connections 101, 3 the chimera faces 102 and 104, 4 the ablating walls 306 and 307; table t holds
    ! the rows sum(nrow(1:t-1)) + 1 to sum(nrow(1:t)). After the partition the walls' and the connections' tables hold
    ! the rows of the records this rank works on only, each from the first row it had (keep_own_rows); nrow keeps the
    ! counts of the read
    integer                                          :: nrow(4) = 0
    type(bc_wall_type),    dimension(:), allocatable :: bcw              ! the walls 301-305
    type(bc_conn_type),    dimension(:), allocatable :: bcc              ! the connections 101
    type(bc_chim_type),    dimension(:), allocatable :: bch              ! the chimera faces 102 and 104
    type(bc_abl_type),     dimension(:), allocatable :: bca              ! the ablating walls 306 and 307
    ! The values of the records this rank works on (bc_val_type), the row bc%val: every record from the read of
    ! bc.txt to the partition, then the rank's own (keep_own_values); n_val: its rows
    type(bc_val_type),     dimension(:), allocatable :: bcv
    integer                                          :: n_val = 0
    ! The ghost gas-pressure stencil of the connections, bcpg(1:6, row) with the rows of bcc (the rank's own after
    ! the partition, as bcc), filled by Fill_Ghost_p as bcv%Tg is by the ghost fill; allocated under the Darcy closure only
    real(R8), dimension(:,:), allocatable            :: bcpg
    ! The tr-bdf2 step only: the b-weighted halves of the face flow of the connections over the step, bcaif(1:2, row)
    ! with the rows of bcc (1 this cell's Gamma, 2 the neighbour's)
    real(R8), dimension(:,:), allocatable            :: bcaif
    integer                                          :: n_nul = 0        ! the null faces of bc.txt (type 0), kept apart
    type(bc_null_type),    dimension(:), allocatable :: nul              ! from bc: block, cell and face of each
    type(FUSS_bc_tr_type), dimension(:), allocatable :: bctr             ! the tr-bdf2 step only: per open face
    type(periodic_pair_type), dimension(:), allocatable :: per           ! Pairs of periodic faces (201), Setup_Periodic
    ! MPI local BC indices (built by build_local_bc_index)
    integer                                          :: n_local_bc = 0
    integer, dimension(:), allocatable               :: local_bc_idx
    integer                                          :: n_local_bs = 0
    integer, dimension(:), allocatable               :: local_bs_idx
    integer                                          :: n_local_nul = 0  ! the null faces of the blocks of this rank
    integer, dimension(:), allocatable               :: local_nul_idx    ! (indices of nul)
    ! The same local BC indices grouped by block and face, for BC_Fluxes: the records of face f
    ! of block b are local_bf_idx(local_bf_first(b,f) : local_bf_first(b,f) + local_bf_count(b,f) - 1)
    integer, dimension(:,:), allocatable             :: local_bf_first
    integer, dimension(:,:), allocatable             :: local_bf_count   ! 0 on blocks of other ranks
    integer, dimension(:), allocatable               :: local_bf_idx
  end type FUSS_domain_type

  type :: FUSS_simulation_type
    type(FUSS_domain_type), dimension(:), allocatable  :: domain
    type(ORION_data), dimension(:), allocatable        :: IOfield
  end type FUSS_simulation_type
  !! ------------------------------------------------------
  !! ------------------------------------------------------

end module FUSS_Advanced_Types_m