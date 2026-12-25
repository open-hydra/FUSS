!> The Darcy pressure equation of the type-2 gas closure:
!> the first equation in FUSS that is not advanced by the explicit RK loop.
!>
!> Once per material step, after Copy_State and before the RK stages,
!> Solve_Pressure solves the backward-Euler, coefficient-lagged mass balance
!>     (eta^n p - eta^(n-1) p^n) V/dt - sum_f A_f (Gamma_f grad p)_f . n_f = pi V
!> (PATO DarcyLawMassModel.C:84-90 with fvm::ddt(Eta, p) and the lagged
!> Gamma of :113-119) for p^(n+1); every RK stage then reads p^(n+1) as frozen
!> data (the gas storage in E, the gas enthalpy flux grad.(h_g Gamma grad p)).
!> Two sweep kinds behind [FUSS-Darcy] solver: line-implicit Thomas sweeps
!> along the open-face direction of a block (`tridiag`, exact in one sweep on
!> a 1-D line) and damped Jacobi (`pseudo`, the fallback of a block whose open
!> faces lie in several directions or none). Both are block-Jacobi over lines
!> or cells of the SAME iterate -- every sweep reads p and writes p_new, then
!> copies -- so the sweep count and the result do not depend on the thread
!> count; the stop test is on the cell mass residual relative to the largest
!> term of the balance (max reductions, order-independent).
!>
!> Everything here runs inside the `!$omp parallel` region of Explicit_Step
!> (orphaned `!$omp do` / `single`, never `parallel do`), except the setup
!> entries, which run serially (an orphaned `!$omp do` outside a parallel
!> region executes on the one thread).
!>
!> MPI: a block connection between two ranks carries the
!> pressure halo every sweep (Fill_Ghost_p) with the tangential stencil
!> pg(3:6); the neighbour's lagged Gamma at the source cell once a step and
!> its h_g Gamma every stage (kept in this rank's copy of the remote block,
!> where the connection rows read them); the sweep control is a MAX over the
!> ranks, so every rank sweeps the same count; the correction groups sum on
!> root and their corrections come back (Group_Corrections). Every result is
!> the one rank's, bit for bit. MPI calls on the master thread only (FUNNELED).
module FUSS_Mod_Darcy
  use FUSS_Mod_MPI, only: mpi_stop_all
  use FUSS_Mod_MPI, only: fuss_abort_in_thread
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none
  private
  public :: Darcy_Assign_Setup, Darcy_Setup_Blocks, Darcy_Init_Cells, Solve_Pressure, Fill_Ghost_p
  public :: Darcy_Energy_Flux, Darcy_Residual, Darcy_Update_Velocity, Darcy_Print_Setup, Darcy_Is_Open
  public :: Darcy_First_Step_Pending, Darcy_First_Step_History, Darcy_Restore_State
  public :: Darcy_Mass_Correction
  public :: Darcy_Stage_Wall_Pressures, Darcy_Energy_Flux_TR

  !> A new run's first step has no history for the mid-step extrapolations
  !> of Solve_Pressure (T_prev = T, eta^(n-1) = eta^n): Explicit_Step runs
  !> it twice, the second time with the history taken from the first pass
  !> (Darcy_First_Step_History). Cleared after that; never set on a restart,
  !> whose history comes from the solution file.
  logical, save :: first_step_pending = .false.

  !> Per-block work arrays of the sweeps: module state, hence SHARED under
  !> OpenMP (the loops that fill them are worksharing loops of one team).
  type :: darcy_work_t
    real(R8), allocatable :: res(:,:,:)    ! cell mass residual r_c [kg/s]: inflows + pi V - storage
    real(R8), allocatable :: dgl(:,:,:)    ! line-implicit diagonal: storage + conductances of the line direction + C_w
    real(R8), allocatable :: dga(:,:,:)    ! Jacobi diagonal: storage + every conductance + C_w
    real(R8), allocatable :: rhs(:,:,:)    ! right-hand side of the line rows
    real(R8), allocatable :: lo(:,:,:)     ! coefficient of p(c-1) along the line (= -C of the lower face)
    real(R8), allocatable :: hi(:,:,:)     ! coefficient of p(c+1) along the line (= -C of the upper face)
    real(R8), allocatable :: g(:,:,:,:)    ! energy pass: cell tensor h_g Gamma (9, row-major)
    real(R8), allocatable :: cq(:,:,:)     ! quasi-steady: gas released but not yet expelled at the step start [kg/m3]
    real(R8), allocatable :: dgx(:,:,:)    ! line-implicit: the part of dgl from the faces across the lines
    real(R8), allocatable :: cx(:,:,:,:)   ! line-implicit: C of the cross faces, (- first, + first, - second, + second)
    ! time-scheme = tr-bdf2 (allocated only then, in Darcy_Setup_Blocks)
    real(R8), allocatable :: f0(:,:,:)     ! F_0 [kg/s]: net inflow at (p^n, Gamma_0), the explicit part of both stages
    real(R8), allocatable :: xs(:,:,:)     ! X_c [kg/s]: the stage's explicit cell term, in place of pi V
    real(R8), allocatable :: etac(:,:,:)   ! eta_c: the stage's storage coefficient [kg/m3/Pa]
    real(R8), allocatable :: e1(:,:,:)     ! eta_1: stage 1's coefficient, the eta_st of the step
    real(R8), allocatable :: flx(:,:,:)    ! net inflow [kg/s] of the last Assemble_Stage pass (F_gamma after stage gamma)
    real(R8), allocatable :: af(:,:,:,:)   ! (6, cell): b-weighted one-sided face sums a_L, a_R of the cell's +i, +j, +k face
  end type darcy_work_t
  type(darcy_work_t), allocatable, save :: wk(:)

  ! Sweep control, shared by the team (reductions land here).
  real(R8), save :: resid_max = 0.0d0, resid_blk = 0.0d0, rref_max = 0.0d0, fmax = 0.0d0, smax = 0.0d0
  real(R8), save :: dp_max = 0.0d0, floor_max = 0.0d0
  real(R8), allocatable, save :: resb(:)
  integer,  save :: nsweep = 0
  logical,  save :: done = .false., diag_started = .false.

  ! Correction groups: line-implicit blocks joined through 101
  ! faces and laid out along one line coordinate, whose line-uniform correction
  ! is solved together. grp(b): the block's group (0: the block's own
  ! correction); its cells at line position s sit at the group position
  ! goff(b) + s (gsgn = +1) or goff(b) + n_b - s + 1 (gsgn = -1); gnpos(g):
  ! positions of group g. ccon(c101(ii)): the conductance of 101 entry ii's
  ! connection row (Assemble); c101(ii) = the ordinal of entry ii among the 101
  ! entries (0: not a 101 entry), n101 of them (Setup_Groups).
  integer,  allocatable, save :: grp(:), goff(:), gsgn(:), gnpos(:), c101(:)
  integer,  save :: ngrp = 0, n101 = 0
  real(R8), allocatable, save :: ccon(:)
  ! The flat layout of the groups' summed systems (Group_Corrections), the same on
  ! every rank: block b's partial sums at line position s (residual, diagonal,
  ! lower, upper) at gpart(b) + 4 (s - 1) + 1..4; the conductance and the
  ! pressure change of connection entry ii at gconn(ii) + 1..2 (-1: none); glen
  ! values. Group g's corrections at gdoff(g) + 1..gnpos(g), ndl in all.
  integer,  allocatable, save :: gpart(:), gconn(:), gdoff(:)
  integer,  save :: glen = 0, ndl = 0

  ! time-scheme = tr-bdf2 (obj_darcy%trbdf2, set in FUSS_setup, false under quasi-steady): the TR-BDF2
  ! pressure step (Solve_Pressure_TR). Its constants gamma = 2 - sqrt 2, d = gamma/2, w = sqrt 2/4 (the weights
  ! of the states n, gamma, n+1 are w, w, d), the Picard re-solves per stage (1; 0 = the predicted coefficients only).
  real(R8), parameter :: TR_G = 2.0d0 - sqrt(2.0d0), TR_D = 1.0d0 - sqrt(0.5d0), TR_W = 0.25d0 * sqrt(2.0d0)
  integer,  parameter :: TR_NPICARD = 1
  ! The components of the 101 graph: the blocks joined through block connections, periodic
  ! faces included (IO_BC reads a 201 face as a 101 record with per /= 0); cmp(b) = 1..ncmp, the same on every
  ! rank. The backward-Euler fallback is decided per component.
  integer,  allocatable, save :: cmp(:)
  integer,  save :: ncmp = 0
  ! Per block, the checks of this step's stage solves (fallb: 1 = a stage pressure outside the gas table of its
  ! cell's material, or a stored gas eta_c p <= 0; 2 = a stage pressure that is not finite, 3 = an eta_c that is not
  ! finite beside a finite pressure; pminb, pmaxb: the extremes of the checked finite pressures / p-ref),
  ! the decision of its component (act: re-solved by backward Euler), the stage-1 residual kept for darcy.txt;
  ! fall_blk, pmin_blk, pmax_blk are the team's reduction targets, any_fall the step's decision.
  real(R8), allocatable, save :: fallb(:), pminb(:), pmaxb(:), resb1(:)
  logical,  allocatable, save :: act(:)
  real(R8), save :: fall_blk = 0.0d0, pmin_blk = 0.0d0, pmax_blk = 0.0d0, dp1 = 0.0d0
  integer,  save :: nsw_g = 0, nsw_1 = 0, nsw_be = 0
  logical,  save :: any_fall = .false.
  logical,  save :: nan_noticed = .false.     ! TR_Log's NOTICE of a stage value that is not finite, once per run

contains

  ! ---------------------------------------------------------------------------
  !  setup
  ! ---------------------------------------------------------------------------

  !> Ini-derived settings (Assign_Setup, after Field_List_Init): the open
  !> code list and the description. The guard on root has already refused a
  !> bad list; this is the belt on every rank.
  subroutine Darcy_Assign_Setup ()
    use FUSS_Config_Types_m, only: obj_darcy
    use FUSS_Register_Darcy, only: Parse_Open_Codes
    implicit none
    logical :: ok
    character(len=64) :: bad

    call Parse_Open_Codes( obj_darcy%open_bc_types, obj_darcy%open_codes, obj_darcy%n_open, ok, bad )
    if ( .not. ok ) then
      write(*,'(A)') ' [ERROR] [FUSS-Darcy] open-bc-types: bad token "'//trim(bad)//'"'
      call mpi_stop_all ( 'Darcy set-up error (see above)' )
    endif
    obj_darcy%description = 'type-2 gas closure: Darcy pressure equation, solver '//trim(obj_darcy%solver)

  end subroutine Darcy_Assign_Setup


  !> .true. when a face of this BC code is open to the gas (p = p_w).
  pure logical function Darcy_Is_Open ( bctype ) result ( open )
    use FUSS_Config_Types_m, only: obj_darcy
    implicit none
    integer, intent(in) :: bctype
    integer :: k
    ! An ablating wall (306, 307) is open to its own pyrolysis gas whatever
    ! open-bc-types says: a face that blows the gas
    ! in its surface balance cannot be sealed in the pressure equation.
    open = ( bctype == 306 .or. bctype == 307 )
    if ( open ) return
    do k = 1, obj_darcy%n_open
      if ( obj_darcy%open_codes(k) == bctype ) open = .true.
    enddo
  end function Darcy_Is_Open


  !> End-of-step coefficient of the stored gas, eta* = 2 eta^n - eta^(n-1)
  !> limited: eta ~ 1/T, so a cell whose
  !> temperature more than doubles in one step (a step-change wall on a coarse
  !> cell: 298 -> 663 K) makes the linear extrapolation negative, the storage
  !> diagonal negative and the line solve return a negative pressure (the Baum &
  !> Atreya case). Below eta^n/2 the extrapolation falls back to
  !> eta^n (first order for that step). Assemble and the post-solve update use
  !> this one function, so G^(n+1) = eta* p^(n+1) is the same expression.
  pure real(R8) function Eta_Star ( eta, eta_prev ) result ( es )
    implicit none
    real(R8), intent(in) :: eta, eta_prev
    es = 2.0d0 * eta - eta_prev
    if ( es < 0.5d0 * eta ) es = eta
  end function Eta_Star


  !> Per-block solver choice and the work
  !> arrays. Called after Setup_BC on every rank. A block whose open faces lie
  !> in exactly one index direction is swept line-implicitly along it when
  !> solver = tridiag; two or three directions, or none, use the Jacobi sweep.
  subroutine Darcy_Setup_Blocks ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m,    only: obj_darcy
    use FUSS_Mod_MPI,           only: is_local_block
    use FUSS_Mod_GhostExchange, only: connection_source_boxes
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    ! Local
    integer :: b, i, d, nd, ni, nj, nk, it, bs
    integer :: blo(3, domain%nb), bhi(3, domain%nb)
    logical :: hasdir(3), changed
    integer, allocatable :: nopen(:)

    if ( allocated(obj_darcy%blk_dir) ) deallocate( obj_darcy%blk_dir )
    allocate( obj_darcy%blk_dir( domain%nb ) )
    obj_darcy%blk_dir = 0
    if ( allocated(wk) )   deallocate( wk )
    if ( allocated(resb) ) deallocate( resb )
    allocate( wk( domain%nb ), resb( domain%nb ) )
    resb = 0.0d0

    allocate( nopen(domain%nb) )
    do b = 1, domain%nb
      hasdir = .false.
      do i = 1, domain%nbound
        if ( domain%bc(i)%b /= b ) cycle
        if ( Darcy_Is_Open( domain%bc(i)%type ) ) hasdir( ( domain%bc(i)%f + 1 ) / 2 ) = .true.
      enddo
      nd = count( hasdir )
      nopen(b) = nd
      if ( trim(obj_darcy%solver) == 'tridiag' .and. nd == 1 ) then
        do d = 1, 3
          if ( hasdir(d) ) obj_darcy%blk_dir(b) = d
        enddo
      endif
    enddo

    ! A block with no open face whose 101 face ends the lines of a line-implicit
    ! block continues them: its lines start at the connection. An earlier version
    ! fell to the damped Jacobi sweep, and R5's type-2 variant (two blocks in
    ! a row, the second sealed) took 12k-28k sweeps a step.
    if ( trim(obj_darcy%solver) == 'tridiag' ) then
      do it = 1, domain%nb
        changed = .false.
        do i = 1, domain%nbound
          if ( domain%bc(i)%type /= 101 ) cycle
          b = domain%bc(i)%b ; bs = domain%bc(i)%bs
          if ( obj_darcy%blk_dir(b) /= 0 .or. nopen(b) /= 0 .or. obj_darcy%blk_dir(bs) == 0 ) cycle
          if ( ( domain%bc(i)%fs + 1 ) / 2 /= obj_darcy%blk_dir(bs) ) cycle
          obj_darcy%blk_dir(b) = ( domain%bc(i)%f + 1 ) / 2
          changed = .true.
        enddo
        if ( .not. changed ) exit
      enddo
    endif

    call Setup_Groups ( domain )
    if ( allocated(ccon) ) deallocate( ccon )
    allocate( ccon( max(n101, 1) ) )
    ccon = 0.0d0

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      ni = domain%blk(b)%dim(1) ; nj = domain%blk(b)%dim(2) ; nk = domain%blk(b)%dim(3)
      allocate( wk(b)%res(ni,nj,nk), wk(b)%dgl(ni,nj,nk), wk(b)%dga(ni,nj,nk), wk(b)%rhs(ni,nj,nk), &
                wk(b)%lo(ni,nj,nk), wk(b)%hi(ni,nj,nk), wk(b)%g(9,ni,nj,nk), wk(b)%cq(ni,nj,nk), &
                wk(b)%dgx(ni,nj,nk), wk(b)%cx(4,ni,nj,nk) )
      wk(b)%res = 0.0d0 ; wk(b)%dgl = 0.0d0 ; wk(b)%dga = 0.0d0 ; wk(b)%rhs = 0.0d0
      wk(b)%lo  = 0.0d0 ; wk(b)%hi  = 0.0d0 ; wk(b)%g   = 0.0d0 ; wk(b)%cq  = 0.0d0
      wk(b)%dgx = 0.0d0 ; wk(b)%cx  = 0.0d0
    enddo

    ! the tr-bdf2 work arrays, the components of the 101 graph and the per-block checks
    if ( obj_darcy%trbdf2 ) then
      do b = 1, domain%nb
        if ( .not. is_local_block(b) ) cycle
        ni = domain%blk(b)%dim(1) ; nj = domain%blk(b)%dim(2) ; nk = domain%blk(b)%dim(3)
        allocate( wk(b)%f0(ni,nj,nk), wk(b)%xs(ni,nj,nk), wk(b)%etac(ni,nj,nk), wk(b)%e1(ni,nj,nk), &
                  wk(b)%flx(ni,nj,nk), wk(b)%af(6,ni,nj,nk) )
        wk(b)%f0 = 0.0d0 ; wk(b)%xs = 0.0d0 ; wk(b)%etac = 0.0d0 ; wk(b)%e1 = 0.0d0 ; wk(b)%flx = 0.0d0
        wk(b)%af = 0.0d0
      enddo
      call Setup_Components ( domain )
      if ( allocated(fallb) ) deallocate( fallb, pminb, pmaxb, resb1, act )
      allocate( fallb(domain%nb), pminb(domain%nb), pmaxb(domain%nb), resb1(domain%nb), act(domain%nb) )
      fallb = 0.0d0 ; pminb = 0.0d0 ; pmaxb = 0.0d0 ; resb1 = 0.0d0 ; act = .false.
    endif

    ! a block on another rank that is the source of a connection into a block of
    ! this one: the energy pass reads its h_g Gamma at the
    ! source cells, which Exchange_G_Halo brings every stage; held over the
    ! bounding box of those cells (the indices of the block)
    call connection_source_boxes ( domain, blo, bhi )
    do bs = 1, domain%nb
      if ( any( bhi(:,bs) < blo(:,bs) ) ) cycle
      allocate( wk(bs)%g(9, blo(1,bs):bhi(1,bs), blo(2,bs):bhi(2,bs), blo(3,bs):bhi(3,bs)) )
      wk(bs)%g = 0.0d0
    enddo

  end subroutine Darcy_Setup_Blocks


  !> Caches of the initial state (Setup_Data_Structure, after the pyrolysis
  !> caches). The history of the scheme -- eta_prev (eta^(n-1), the
  !> equation-of-state coefficient one step back), eta_st (the coefficient of
  !> the stored gas, G = eta_st p) and T_prev -- comes from the solution file
  !> on a restart (Read_vtk_tec), so that a restarted run continues the
  !> continuous one; a new run (or a file without them: negative sentinels)
  !> starts from the equation of state, eta_prev = eta_st = eta(p0, T0, chi0),
  !> PATO's Eta.oldTime() at start-up. The velocity needs ghosts and metrics
  !> and is filled later by Darcy_Update_Velocity.
  subroutine Darcy_Init_Cells ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_sim_param, obj_darcy
    use FUSS_Lib_Pyrolysis,  only: Darcy_Cell_Coeffs
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: b, i, j, k, m
    real(R8) :: eta, Gam(3,3), eps, rho_g, h

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        m = nint( domain%blk(b)%matID(i,j,k) )
        call Darcy_Cell_Coeffs( m, domain%blk(b)%p_pg(i,j,k), domain%blk(b)%T(i,j,k), domain%blk(b)%chi(:,i,j,k), &
                                [b, i, j, k], eta, Gam, eps, rho_g, h )
        domain%blk(b)%eta_pg(i,j,k)   = eta
        if ( domain%blk(b)%eta_prev(i,j,k) < 0.0d0 ) domain%blk(b)%eta_prev(i,j,k) = eta
        if ( domain%blk(b)%eta_st(i,j,k)   < 0.0d0 ) domain%blk(b)%eta_st(i,j,k)   = eta
        domain%blk(b)%eta_stO(i,j,k)  = domain%blk(b)%eta_st(i,j,k)
        domain%blk(b)%gam_pg(:,i,j,k) = Pack9( Gam )
        domain%blk(b)%pi_pg(i,j,k)    = 0.0d0
        domain%blk(b)%p_pgO(i,j,k)    = domain%blk(b)%p_pg(i,j,k)
        if ( obj_darcy%trbdf2 ) then
          ! the tr-bdf2 history; negative = none (a new run, or a restart file without it).
          ! dt_prev < 0 stays: Solve_Pressure_TR then takes the linear eta_gamma for one step.
          if ( domain%blk(b)%p_prev(i,j,k)      < 0.0d0 ) domain%blk(b)%p_prev(i,j,k)      = domain%blk(b)%p_pg(i,j,k)
          if ( domain%blk(b)%eta_st_prev(i,j,k) < 0.0d0 ) domain%blk(b)%eta_st_prev(i,j,k) = domain%blk(b)%eta_st(i,j,k)
        endif
      enddo ; enddo ; enddo
    enddo
    first_step_pending = obj_sim_param%newrun

  end subroutine Darcy_Init_Cells


  logical function Darcy_First_Step_Pending () result ( pending )
    implicit none
    pending = first_step_pending
  end function Darcy_First_Step_Pending


  !> History for the second pass of a new run's first step, from the first
  !> pass's end state (T, chi, p_pg) and start state (TO, chiO, p_pgO):
  !> T_prev = 2 TO - T, so that Solve_Pressure's T* = TO + (TO - T_prev)/2
  !> is the predicted mid-step temperature, and eta^(n-1) = 2 eta^n - eta(end),
  !> so that its eta* is the predicted end-of-step coefficient. Inside the
  !> parallel region.
  subroutine Darcy_First_Step_History ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy
    use FUSS_Lib_Pyrolysis, only: Darcy_Cell_Coeffs
    use FUSS_Mod_MPI,       only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: b, i, j, k, m
    real(R8) :: eta_end, Gam(3,3), eps, rho_g, h

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      !$omp do collapse(3) schedule(static) private(i,j,k,m,eta_end,Gam,eps,rho_g,h)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        m = nint( domain%blk(b)%matID(i,j,k) )
        call Darcy_Cell_Coeffs( m, domain%blk(b)%p_pg(i,j,k), domain%blk(b)%T(i,j,k), domain%blk(b)%chi(:,i,j,k), &
                                [b, i, j, k], eta_end, Gam, eps, rho_g, h )
        domain%blk(b)%T_prev(i,j,k)  = 2.0d0 * domain%blk(b)%TO(i,j,k) - domain%blk(b)%T(i,j,k)
        domain%blk(b)%eta_prev(i,j,k) = 2.0d0 * domain%blk(b)%eta_pg(i,j,k) - eta_end
        if ( obj_darcy%trbdf2 ) then
          ! tr-bdf2: the linear history of p and of the stored-gas coefficient for the second pass
          ! (dt_prev = this step's dt: the first pass set it)
          domain%blk(b)%p_prev(i,j,k)      = 2.0d0 * domain%blk(b)%p_pgO(i,j,k)   - domain%blk(b)%p_pg(i,j,k)
          domain%blk(b)%eta_st_prev(i,j,k) = 2.0d0 * domain%blk(b)%eta_stO(i,j,k) - domain%blk(b)%eta_st(i,j,k)
        endif
      enddo ; enddo ; enddo
      !$omp end do
    enddo
    !$omp single
    first_step_pending = .false.
    !$omp end single

  end subroutine Darcy_First_Step_History


  !> Back to the start of the step (T, chi, p_pg, eta_st and the property caches)
  !> for the second pass. Inside the parallel region; ghosts are refilled by
  !> the stage loop.
  subroutine Darcy_Restore_State ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Lib_Pyrolysis, only: Solid_State
    use FUSS_Mod_MPI,       only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: b, i, j, k, m
    real(R8) :: tau, eps

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      !$omp do collapse(3) schedule(static) private(i,j,k,m,tau,eps)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        m = nint( domain%blk(b)%matID(i,j,k) )
        domain%blk(b)%T(i,j,k)      = domain%blk(b)%TO(i,j,k)
        domain%blk(b)%chi(:,i,j,k)  = domain%blk(b)%chiO(:,i,j,k)
        domain%blk(b)%p_pg(i,j,k)   = domain%blk(b)%p_pgO(i,j,k)
        domain%blk(b)%eta_st(i,j,k) = domain%blk(b)%eta_stO(i,j,k)
        call Solid_State( m, domain%blk(b)%T(i,j,k), domain%blk(b)%chi(:,i,j,k), domain%blk(b)%rho_s(i,j,k), &
                          domain%blk(b)%cp_s(i,j,k), domain%blk(b)%k_s(i,j,k), tau, eps )
      enddo ; enddo ; enddo
      !$omp end do
    enddo

  end subroutine Darcy_Restore_State


  !> End-of-step closure of the gas mass.
  !> The solve produced pi* dt of gas per unit volume, from the kinetics at the
  !> extrapolated mid-step temperature; the RK stages decomposed the solid by
  !> the realised dm_s = sum_r eps_rho_F_r (chi_r^(n+1) - chi_r^n). The
  !> difference (O(dt^3) per step, large when kappa dt ~ 1) goes into the
  !> stored gas, G^(n+1) += dm_s - (pi* - pi-source) dt, and T is re-inverted
  !> at constant E: gas mass is then conserved exactly (M_s + M_g + M_out of
  !> the energy budget), the gas left over leaves in the next step's solve
  !> with its own enthalpy, and no mass is ever priced at the absolute h_g --
  !> without it the mismatch moved T by 0.6 K on the 1000 K adiabatic 0-D gate
  !> at first order in dt (2026-10-09). Not under quasi-steady (no stored gas
  !> in E). Inside the parallel region, after the last RK stage.
  subroutine Darcy_Mass_Correction ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy, obj_pyrolysis
    use FUSS_Lib_Pyrolysis,  only: Energy_Of2, Temperature_Of2, Solid_State, Reaction_Rate
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: b, i, j, k, m, r
    real(R8) :: dm, E, T_new, tau, eps, G, Gold, deficit, avail
    logical  :: all_r

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      !$omp do collapse(3) schedule(static) private(i,j,k,m,r,dm,E,T_new,tau,eps,G,Gold,deficit,avail,all_r)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        m  = nint( domain%blk(b)%matID(i,j,k) )
        dm = 0.0d0
        do r = obj_pyrolysis%mat_sub_offset(m-1) + 1, obj_pyrolysis%mat_sub_offset(m)
          dm = dm + obj_pyrolysis%reac(r)%eps_rho_F * ( domain%blk(b)%chi(r,i,j,k) - domain%blk(b)%chiO(r,i,j,k) )
        enddo
        dm = dm - ( domain%blk(b)%pi_pg(i,j,k) - obj_darcy%pi_source ) * domain%blk(b)%dtlocal(i,j,k)
        if ( dm == 0.0d0 ) cycle
        if ( obj_darcy%quasi_steady ) then
          ! no stored gas: the difference waits in the carry, eta_st - eta_prev
          ! (Solve_Pressure set eta_st = eta_prev + carry/p), for the next solve
          domain%blk(b)%eta_st(i,j,k) = domain%blk(b)%eta_st(i,j,k) + dm / domain%blk(b)%p_pg(i,j,k)
          cycle
        endif
        E = Energy_Of2( m, domain%blk(b)%T(i,j,k), domain%blk(b)%chi(:,i,j,k), domain%blk(b)%p_pg(i,j,k), &
                        domain%blk(b)%eta_st(i,j,k) * domain%blk(b)%p_pg(i,j,k) )
        ! The predicted production can exceed the realised one by a whole step
        ! (threshold kinetics: a cell that drops back below T_thr during the
        ! stages). When the correction would empty the stored gas (a negative
        ! pressure for the next solve otherwise; the Baum & Atreya case with a step
        ! wall), the solid supplies the deficit, up to a tenth of
        ! the start-of-step gas: the reactions that ran this step (or can run at
        ! T) advance further, in proportion to what each has left. E is held, so
        ! T comes out of the re-inversion below with the extra endotherm, and
        ! the gas mass stays exact. A run whose stored gas stays positive never
        ! enters this branch.
        Gold = domain%blk(b)%eta_stO(i,j,k) * domain%blk(b)%p_pgO(i,j,k)
        G    = domain%blk(b)%eta_st(i,j,k) * domain%blk(b)%p_pg(i,j,k)
        if ( G + dm <= 0.0d0 ) then
          deficit = 0.1d0 * Gold - ( G + dm )
          ! the reactions that ran this step (or can run at T) first; if they
          ! cannot cover it (the prediction crossed a threshold the stages did
          ! not reach: instant kinetics, a whole cell predicted), every reaction
          ! with mass left -- the cell decomposes now, as the solve assumed
          all_r = .false.
          avail = 0.0d0
          do r = obj_pyrolysis%mat_sub_offset(m-1) + 1, obj_pyrolysis%mat_sub_offset(m)
            if ( domain%blk(b)%chi(r,i,j,k) > domain%blk(b)%chiO(r,i,j,k) .or. &
                 Reaction_Rate( m, r, domain%blk(b)%T(i,j,k) ) > 0.0d0 ) &
              avail = avail + obj_pyrolysis%reac(r)%eps_rho_F * ( 1.0d0 - domain%blk(b)%chi(r,i,j,k) )
          enddo
          if ( avail < deficit ) then
            all_r = .true.
            avail = 0.0d0
            do r = obj_pyrolysis%mat_sub_offset(m-1) + 1, obj_pyrolysis%mat_sub_offset(m)
              avail = avail + obj_pyrolysis%reac(r)%eps_rho_F * ( 1.0d0 - domain%blk(b)%chi(r,i,j,k) )
            enddo
          endif
          ! as much as the solid has, up to the target; only a solid that
          ! cannot keep the stored gas positive stops the run
          deficit = min( deficit, avail )
          if ( G + dm + deficit <= 0.0d0 ) then
            write(*,'(A,4I6)') ' [ERROR] Darcy: the end-of-step gas correction empties the stored gas at b, i, j, k =', b, i, j, k
            write(*,'(A,ES14.6,A,ES14.6,A,ES14.6)') '         stored G = ', G, ' kg/m3, realised - predicted = ', dm, &
              ' kg/m3, decomposable solid left = ', avail
            write(*,'(A)') '         (reduce the time step, or smooth the kinetics near its threshold temperature)'
#ifdef USE_MPI
            call fuss_abort_in_thread ( 1 )   ! with MPI; the line below is then not reached
#endif
            error stop 1
          endif
          do r = obj_pyrolysis%mat_sub_offset(m-1) + 1, obj_pyrolysis%mat_sub_offset(m)
            if ( all_r .or. domain%blk(b)%chi(r,i,j,k) > domain%blk(b)%chiO(r,i,j,k) .or. &
                 Reaction_Rate( m, r, domain%blk(b)%T(i,j,k) ) > 0.0d0 ) &
              domain%blk(b)%chi(r,i,j,k) = domain%blk(b)%chi(r,i,j,k) + ( deficit / avail ) * ( 1.0d0 - domain%blk(b)%chi(r,i,j,k) )
          enddo
          dm = dm + deficit
        endif
        domain%blk(b)%eta_st(i,j,k) = ( domain%blk(b)%eta_st(i,j,k) * domain%blk(b)%p_pg(i,j,k) + dm ) / domain%blk(b)%p_pg(i,j,k)
        call Temperature_Of2( m, E, domain%blk(b)%chi(:,i,j,k), domain%blk(b)%p_pg(i,j,k), &
                              domain%blk(b)%eta_st(i,j,k) * domain%blk(b)%p_pg(i,j,k), domain%blk(b)%T(i,j,k), T_new, b, i, j, k )
        domain%blk(b)%T(i,j,k) = T_new
        call Solid_State( m, T_new, domain%blk(b)%chi(:,i,j,k), domain%blk(b)%rho_s(i,j,k), &
                          domain%blk(b)%cp_s(i,j,k), domain%blk(b)%k_s(i,j,k), tau, eps )
      enddo ; enddo ; enddo
      !$omp end do
    enddo

  end subroutine Darcy_Mass_Correction


  !> Set-up banner lines (root).
  subroutine Darcy_Print_Setup ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer :: b, k
    character(len=64) :: codes
    character(len=8)  :: tok

    codes = ''
    do k = 1, obj_darcy%n_open
      write(tok,'(I0)') obj_darcy%open_codes(k)
      codes = trim(codes)//' '//trim(tok)
    enddo
    write(*,'(A)') ' Darcy pressure equation (type 2)'
    write(*,'(A,T35,A)') '   Solver', trim(obj_darcy%solver)
    do b = 1, domain%nb
      if ( obj_darcy%blk_dir(b) > 0 ) then
        write(*,'(A,I0,T35,A,I0)') '   Block ', b, 'line-implicit along direction ', obj_darcy%blk_dir(b)
      else
        write(*,'(A,I0,T35,A)') '   Block ', b, 'damped Jacobi sweep (pseudo)'
      endif
    enddo
    write(*,'(A,T35,A)') '   Open BC codes', trim(adjustl(codes))
    write(*,'(A,T35,ES12.4,A,ES12.4)') '   p-init, p-wall [Pa]', obj_darcy%p_init, '  ', obj_darcy%p_wall
    write(*,'(A,T35,ES10.2,A,I0)') '   tol, max-iter', obj_darcy%tol, '  ', obj_darcy%max_iter
    write(*,'(A,T35,L1,A,L1)') '   quasi-steady, klinkenberg', obj_darcy%quasi_steady, '  ', obj_darcy%klinkenberg
    if ( obj_darcy%pi_source > 0.0d0 ) &
      write(*,'(A,T35,ES12.4)') '   pi-source [kg/m3/s] (TEST)', obj_darcy%pi_source
    if ( obj_darcy%trbdf2 ) write(*,'(A,T35,A)') '   time-scheme', 'tr-bdf2'

  end subroutine Darcy_Print_Setup


  ! ---------------------------------------------------------------------------
  !  ghost layer
  ! ---------------------------------------------------------------------------

  !> The p instance of Fill_Ghost_Cell: connections copy the
  !> neighbour's cells into the ghost layer and bcpg(1:2) of the record's row (block-Jacobi
  !> across blocks, the value of the previous sweep); every other face mirrors
  !> (zero normal gradient, the impermeable default; open faces take p_w in
  !> the flux, not in the ghost). pg(3:6) is the neighbour's tangential
  !> stencil, as Tg(3:6). Chimera faces are refused under type 2.
  subroutine Fill_Ghost_p ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Global_m,     only: gc
    use FUSS_Parameters_m, only: guide
    use FUSS_Mod_MPI,      only: is_local_block
#ifdef USE_MPI
    use FUSS_Mod_MPI,           only: mpi_size_
    use FUSS_Field_List_m,      only: Field_List_Lookup
    use FUSS_Mod_GhostExchange, only: exchange_ghost_post_recv, exchange_ghost_pack, exchange_ghost_post_send, &
                                      exchange_ghost_wait_unpack, exchange_ghost_wait_send, exchange_ghost_pg, &
                                      ghost_sched
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer :: ii, i, Bm, Im, Jm, Km, Fm, Bs, Is, Js, Ks, Fs, g, Ig, Jg, Kg
    integer :: ia, ja, ka, ib, jb, kb, icc, jcc, kcc, id, jd, kd, d11s, d12s, d21s, d22s
#ifdef USE_MPI
    integer :: fl, fg

    ! a neighbour block on another rank: its pressure in the p_pg halo,
    ! posted before the local work and unpacked after it, as T moves in
    ! Fill_Ghost_Cell; MPI calls on the master thread only (FUNNELED)
    fl = Field_List_Lookup('p_pg')
    if ( mpi_size_ > 1 ) then
      !$omp master
      call exchange_ghost_post_recv ( domain, fl )
      !$omp end master
      !$omp do schedule(static) private(fg)
      do fg = 1, ghost_sched%n_send_faces
        call exchange_ghost_pack ( domain, fl, fg, fg )
      enddo
      !$omp end do
      !$omp master
      call exchange_ghost_post_send ( domain, fl )
      !$omp end master
    endif
#endif

    !$omp do schedule(dynamic) private(ii,i,Bm,Im,Jm,Km,Fm,Bs,Is,Js,Ks,Fs,g,Ig,Jg,Kg)
    do ii = 1, domain%n_local_bc
      i  = domain%local_bc_idx(ii)
      Bm = domain%bc(i)%b ; Im = domain%bc(i)%i ; Jm = domain%bc(i)%j ; Km = domain%bc(i)%k ; Fm = domain%bc(i)%f
      select case ( domain%bc(i)%type )
        case (101)
          Bs = domain%bc(i)%bs
          if ( .not. is_local_block(Bs) ) cycle   ! inter-rank: the p_pg halo, below
          Is = domain%bc(i)%is ; Js = domain%bc(i)%js ; Ks = domain%bc(i)%ks ; Fs = domain%bc(i)%fs
          do g = 1, gc
            Ig = Im - guide(Fm,1)*g ; Jg = Jm - guide(Fm,2)*g ; Kg = Km - guide(Fm,3)*g
            domain%blk(Bm)%p_pg(Ig,Jg,Kg) = domain%blk(Bs)%p_pg( Is + guide(Fs,1)*(g-1), &
                                                                 Js + guide(Fs,2)*(g-1), &
                                                                 Ks + guide(Fs,3)*(g-1) )
            domain%bcpg(g,domain%bc(i)%aux) = domain%blk(Bm)%p_pg(Ig,Jg,Kg)
          enddo
        case (102)
          write(*,'(A)') ' [ERROR] Darcy: chimera (102) faces are refused under gas-closure = type2'
#ifdef USE_MPI
          call fuss_abort_in_thread ( 1 )   ! with MPI; the line below is then not reached
#endif
          error stop 1
        case default
          call Mirror_P ( Im, Jm, Km, Fm, domain%blk(Bm) )
      end select
    enddo

    ! The null faces of the local blocks (domain%nul, type 0): the mirror of the case default above
    !$omp do schedule(dynamic) private(ii,i)
    do ii = 1, domain%n_local_nul
      i = domain%local_nul_idx(ii)
      call Mirror_P ( domain%nul(i)%i, domain%nul(i)%j, domain%nul(i)%k, domain%nul(i)%f, domain%blk(domain%nul(i)%b) )
    enddo

#ifdef USE_MPI
    ! the inter-rank connections: the ghost layers the halo brought and pg(1:gc)
    ! from them, as the branch above sets them; before the stencil below, whose
    ! cells at a block edge can be these ghosts
    if ( mpi_size_ > 1 ) then
      !$omp master
      call exchange_ghost_wait_unpack ( domain, fl )
      !$omp end master
      !$omp barrier
      !$omp do schedule(dynamic) private(ii,i,Bm,Im,Jm,Km,Fm,g,Ig,Jg,Kg)
      do ii = 1, domain%n_local_bc
        i = domain%local_bc_idx(ii)
        if ( domain%bc(i)%type /= 101 ) cycle
        if ( is_local_block( domain%bc(i)%bs ) ) cycle
        Bm = domain%bc(i)%b ; Im = domain%bc(i)%i ; Jm = domain%bc(i)%j ; Km = domain%bc(i)%k ; Fm = domain%bc(i)%f
        do g = 1, gc
          Ig = Im - guide(Fm,1)*g ; Jg = Jm - guide(Fm,2)*g ; Kg = Km - guide(Fm,3)*g
          domain%bcpg(g,domain%bc(i)%aux) = domain%blk(Bm)%p_pg(Ig,Jg,Kg)
        enddo
      enddo
      !$omp end do
    endif
#endif

    ! pg(3:6): the source block's tangential stencil (Fill_BC_Ghost_Connection)
    !$omp do schedule(dynamic) private(ii,i,Bs,Is,Js,Ks,Fs,d11s,d12s,d21s,d22s,ia,ja,ka,ib,jb,kb,icc,jcc,kcc,id,jd,kd)
    do ii = 1, domain%n_local_bs
      i  = domain%local_bs_idx(ii)
      Bs = domain%bc(i)%bs ; Is = domain%bc(i)%is ; Js = domain%bc(i)%js ; Ks = domain%bc(i)%ks ; Fs = domain%bc(i)%fs
      d11s = domain%bc(i)%d11 ; d12s = domain%bc(i)%d12 ; d21s = domain%bc(i)%d21 ; d22s = domain%bc(i)%d22
      select case (Fs)
        case (1:2)
          ia = Is ; ja = Js - d11s ; ka = Ks - d12s ; ib = Is ; jb = Js + d11s ; kb = Ks + d12s
          icc = Is ; jcc = Js - d21s ; kcc = Ks - d22s ; id = Is ; jd = Js + d21s ; kd = Ks + d22s
        case (3:4)
          ia = Is - d11s ; ja = Js ; ka = Ks - d12s ; ib = Is + d11s ; jb = Js ; kb = Ks + d12s
          icc = Is - d21s ; jcc = Js ; kcc = Ks - d22s ; id = Is + d21s ; jd = Js ; kd = Ks + d22s
        case default
          ia = Is - d11s ; ja = Js - d12s ; ka = Ks ; ib = Is + d11s ; jb = Js + d12s ; kb = Ks
          icc = Is - d21s ; jcc = Js - d22s ; kcc = Ks ; id = Is + d21s ; jd = Js + d22s ; kd = Ks
      end select
      domain%bcpg(3,domain%bc(i)%aux) = domain%blk(Bs)%p_pg(ia,ja,ka)
      domain%bcpg(4,domain%bc(i)%aux) = domain%blk(Bs)%p_pg(ib,jb,kb)
      domain%bcpg(5,domain%bc(i)%aux) = domain%blk(Bs)%p_pg(icc,jcc,kcc)
      domain%bcpg(6,domain%bc(i)%aux) = domain%blk(Bs)%p_pg(id,jd,kd)
    enddo

#ifdef USE_MPI
    ! the sends done, the stencil of a connection whose receiving block lives on
    ! another rank goes there (exchange_ghost_pg, as Tg(3:6))
    if ( mpi_size_ > 1 ) then
      !$omp master
      call exchange_ghost_wait_send ( domain, fl )
      call exchange_ghost_pg ( domain )
      !$omp end master
      !$omp barrier
    endif
#endif

  end subroutine Fill_Ghost_p


  !> The ghost gas pressure of face Fm of cell (Im, Jm, Km): the mirror of the cells inside the face, gc layers (a face
  !> that is not a connection or a chimera face, Fill_Ghost_p).
  subroutine Mirror_P ( Im, Jm, Km, Fm, blk )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    use FUSS_Global_m,         only: gc
    implicit none
    integer, intent(in) :: Im, Jm, Km, Fm
    type(FUSS_block_type), intent(inout) :: blk
    ! Local
    integer :: g

    do g = 1, gc
      select case (Fm)
        case(1); blk%p_pg(Im-g,Jm,Km) = blk%p_pg(Im+g-1,Jm,Km)
        case(2); blk%p_pg(Im+g,Jm,Km) = blk%p_pg(Im-g+1,Jm,Km)
        case(3); blk%p_pg(Im,Jm-g,Km) = blk%p_pg(Im,Jm+g-1,Km)
        case(4); blk%p_pg(Im,Jm+g,Km) = blk%p_pg(Im,Jm-g+1,Km)
        case(5); blk%p_pg(Im,Jm,Km-g) = blk%p_pg(Im,Jm,Km+g-1)
        case(6); blk%p_pg(Im,Jm,Km+g) = blk%p_pg(Im,Jm,Km-g+1)
      end select
    enddo

  end subroutine Mirror_P


#ifdef USE_MPI
  !> The neighbour's lagged Gamma at the source cell of every connection from a block
  !> of another rank, into this rank's copy of that block
  !> (deallocate_remote_computation_data keeps its gam_pg): the connection rows of
  !> Assemble and Connection_Mass_Fluxes read it there. Once a step, after the
  !> coefficients. Master thread.
  subroutine Exchange_Gam_Halo ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_GhostExchange, only: entry_send_count, entry_recv_count, entry_send_cell, entry_recv_cell, &
                                      exchange_entry_values, TAG_DARCY_GAM
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer :: e, b, i, j, k, ii, ns, nr
    real(R8), allocatable :: sb(:,:), rb(:,:)

    ns = entry_send_count() ; nr = entry_recv_count()
    if ( ns + nr == 0 ) return
    allocate( sb(9, max(ns,1)), rb(9, max(nr,1)) )
    do e = 1, ns
      call entry_send_cell( e, b, i, j, k )
      sb(:,e) = domain%blk(b)%gam_pg(:,i,j,k)
    enddo
    call exchange_entry_values( 9, sb, rb, TAG_DARCY_GAM )
    do e = 1, nr
      call entry_recv_cell( e, b, i, j, k, ii )
      domain%blk(b)%gam_pg(:,i,j,k) = rb(:,e)
    enddo
    deallocate( sb, rb )
  end subroutine Exchange_Gam_Halo


  !> The neighbour's h_g Gamma of this stage at the source cell of every connection from
  !> a block of another rank, into wk of that block (allocated for it
  !> in Darcy_Setup_Blocks), where Darcy_Energy_Flux's connection rows read it. Every
  !> stage. Master thread.
  subroutine Exchange_G_Halo ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_GhostExchange, only: entry_send_count, entry_recv_count, entry_send_cell, entry_recv_cell, &
                                      exchange_entry_values, TAG_DARCY_G
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer :: e, b, i, j, k, ii, ns, nr
    real(R8), allocatable :: sb(:,:), rb(:,:)

    ns = entry_send_count() ; nr = entry_recv_count()
    if ( ns + nr == 0 ) return
    allocate( sb(9, max(ns,1)), rb(9, max(nr,1)) )
    do e = 1, ns
      call entry_send_cell( e, b, i, j, k )
      sb(:,e) = wk(b)%g(:,i,j,k)
    enddo
    call exchange_entry_values( 9, sb, rb, TAG_DARCY_G )
    do e = 1, nr
      call entry_recv_cell( e, b, i, j, k, ii )
      wk(b)%g(:,i,j,k) = rb(:,e)
    enddo
    deallocate( sb, rb )
  end subroutine Exchange_G_Halo
#endif


  ! ---------------------------------------------------------------------------
  !  the solve
  ! ---------------------------------------------------------------------------

  !> p^(n+1) from the lagged coefficients of the start-of-step state (TO,
  !> chiO, p_pgO), then the derived fields: ghosts, cell velocity, open-face
  !> mass fluxes, eta^(n-1) <- eta^n for the next step.
  subroutine Solve_Pressure ( domain, t_end )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy, obj_pyrolysis, obj_io, obj_sim_param, obj_ablation
    use FUSS_Global_m,       only: FUSS_phase_prefix
    use FUSS_Lib_Pyrolysis,  only: Darcy_Cell_Coeffs, Reaction_Rate, Advance_Reaction
    use FUSS_Mod_MPI,        only: is_local_block, mpi_is_root
#ifdef USE_MPI
    use FUSS_Mod_MPI,        only: mpi_size_, mpi_allreduce_max_r8_array
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    real(R8), intent(in) :: t_end   ! t^(n+1), the time of the darcy.txt rows (domain%time runs at the stage times)
    ! Local
    integer  :: b, i, j, k, m, r, u, ios, bw, iw, jw, kw
    real(R8) :: eta, Gam(3,3), eps, rho_g, h, pi, dt, kap, rel, rw, Tstar, cq
    character(len=256) :: file
#ifdef USE_MPI
    real(R8) :: ctl(4)
#endif

    ! time-scheme = tr-bdf2 (not quasi-steady) takes the TR-BDF2 step instead of the body below
    if ( obj_darcy%trbdf2 ) then
      call Solve_Pressure_TR ( domain, t_end )
      return
    endif

    ! 1. lagged coefficients and the gas production of this step:
    !    pi = sum_r eps_rho_F_r [Advance_Reaction(chi^n, kappa(T*), dt) - chi^n]/dt
    !    + pi-source, eta and Gamma from (p^n, T^n, chi^n). T* is the
    !    mid-step temperature extrapolated from the previous step,
    !    T^n + (T^n - T^(n-1))/2 (T^n itself on the first step of a new run):
    !    with kappa at T^n the gas the solve expels lags the gas the RK
    !    stages release from the solid by O(dt), which the exact 0-D type-2
    !    gates measured as a FIRST-order error (1.7 K at ATC1's 2 ms step,
    !    halving with dt; 2026-10-08) -- PATO's own lag. The extrapolation
    !    makes the expelled mass second-order consistent at no extra cost.
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      !$omp do collapse(3) schedule(static) private(i,j,k,m,r,eta,Gam,eps,rho_g,h,pi,dt,kap,Tstar,cq)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        m  = nint( domain%blk(b)%matID(i,j,k) )
        dt = domain%blk(b)%dtlocal(i,j,k)
        pi = obj_darcy%pi_source
        Tstar = domain%blk(b)%TO(i,j,k) + 0.5d0 * ( domain%blk(b)%TO(i,j,k) - domain%blk(b)%T_prev(i,j,k) )
        do r = obj_pyrolysis%mat_sub_offset(m-1) + 1, obj_pyrolysis%mat_sub_offset(m)
          kap = Reaction_Rate( m, r, Tstar )
          pi  = pi + obj_pyrolysis%reac(r)%eps_rho_F * &
                ( Advance_Reaction( domain%blk(b)%chiO(r,i,j,k), kap, obj_pyrolysis%reac(r)%m, dt ) &
                  - domain%blk(b)%chiO(r,i,j,k) ) / dt
        enddo
        ! Quasi-steady: no stored gas absorbs the difference between the gas
        ! predicted here and the gas the RK stages release, so
        ! Darcy_Mass_Correction carries it, as (eta_st - eta_prev) p (restart
        ! columns all three), into this source: the gas mass is exact with a
        ! one-step lag. A negative carry (more expelled than released) is
        ! taken only down to a zero source; the rest waits for the next step.
        if ( obj_darcy%quasi_steady ) then
          cq = ( domain%blk(b)%eta_st(i,j,k) - domain%blk(b)%eta_prev(i,j,k) ) * domain%blk(b)%p_pgO(i,j,k)
          wk(b)%cq(i,j,k) = cq
          if ( cq /= 0.0d0 ) pi = obj_darcy%pi_source + max( 0.0d0, ( pi - obj_darcy%pi_source ) + cq / dt )
        endif
        call Darcy_Cell_Coeffs( m, domain%blk(b)%p_pgO(i,j,k), domain%blk(b)%TO(i,j,k), domain%blk(b)%chiO(:,i,j,k), &
                                [b, i, j, k], eta, Gam, eps, rho_g, h )
        domain%blk(b)%eta_pg(i,j,k)   = eta
        domain%blk(b)%gam_pg(:,i,j,k) = Pack9( Gam )
        domain%blk(b)%pi_pg(i,j,k)    = pi
      enddo ; enddo ; enddo
      !$omp end do
    enddo

#ifdef USE_MPI
    ! the neighbours' Gamma across the ranks, before the first sweep
    if ( mpi_size_ > 1 ) then
      !$omp barrier
      !$omp master
      call Exchange_Gam_Halo ( domain )
      !$omp end master
      !$omp barrier
    endif
#endif

    ! 2. sweeps: residual of the current iterate (ghosts refreshed first),
    !    stop test, update into p_new, copy. nsweep counts applied updates;
    !    at least one is applied per step, so a line-implicit block solves
    !    its lagged system exactly every step (one sweep on a 1-D line) and
    !    the stop test judges the UPDATED iterate.
    !$omp single
    nsweep = 0 ; done = .false. ; dp_max = 0.0d0
    !$omp end single
    do
      call Fill_Ghost_p( domain )
      !$omp single
      resid_max = 0.0d0 ; fmax = 0.0d0 ; smax = 0.0d0 ; floor_max = 0.0d0
      !$omp end single
      call Assemble( domain )
#ifdef USE_MPI
      ! the sweep control over every rank: one decision, so every
      ! rank sweeps the same count -- one that stopped early would leave the
      ! others waiting in the next halo
      if ( mpi_size_ > 1 ) then
        !$omp barrier
        !$omp master
        ctl = [ resid_max, fmax, smax, floor_max ]
        call mpi_allreduce_max_r8_array ( ctl, 4 )
        resid_max = ctl(1) ; fmax = ctl(2) ; smax = ctl(3) ; floor_max = ctl(4)
        !$omp end master
        !$omp barrier
      endif
#endif
      !$omp single
      rref_max = max( fmax, smax )
      ! The residual cannot be evaluated below the round-off of its largest
      ! terms: each face flux C (p_R - p_L) carries an error of order
      ! epsilon C p, so a converged line solve on a nearly uniform field at
      ! a large permeability (adiabatic0d_type2/heated0d_type2: K = 1e-7 m2, fluxes vanishing as
      ! the source dies) shows |r| ~ epsilon sum_f C_f |p| whatever the sweep
      ! count. floor_max is that bound (64 epsilon times the largest
      ! diagonal-times-pressure term: 16 left the 0-D case at the cap).
      done = ( nsweep >= 1 .and. ( resid_max <= obj_darcy%tol * rref_max .or. resid_max <= floor_max ) ) &
             .or. ( nsweep >= obj_darcy%max_iter )
      !$omp end single
      if ( done ) exit
      call Update( domain )
      !$omp single
      nsweep = nsweep + 1
      !$omp end single
    enddo

#ifdef USE_MPI
    ! the diagnostics of every block for root's darcy.txt: each block's largest
    ! residual from its own rank, the largest change of the step over the ranks
    if ( mpi_size_ > 1 ) then
      !$omp barrier
      !$omp master
      do b = 1, domain%nb
        if ( .not. is_local_block(b) ) resb(b) = 0.0d0
      enddo
      call mpi_allreduce_max_r8_array ( resb, domain%nb )
      ctl(1) = dp_max
      call mpi_allreduce_max_r8_array ( ctl(1:1), 1 )
      dp_max = ctl(1)
      !$omp end master
      !$omp barrier
    endif
#endif

    ! 3. failure, diagnostics (one thread; the arrays are shared)
    !$omp single
    if ( resid_max > obj_darcy%tol * rref_max .and. resid_max > floor_max ) then
      rw = -1.0d0 ; bw = 0 ; iw = 0 ; jw = 0 ; kw = 0
      do b = 1, domain%nb
        if ( .not. is_local_block(b) ) cycle
        do k = 1, domain%blk(b)%dim(3) ; do j = 1, domain%blk(b)%dim(2) ; do i = 1, domain%blk(b)%dim(1)
          if ( abs( wk(b)%res(i,j,k) ) > rw ) then
            rw = abs( wk(b)%res(i,j,k) ) ; bw = b ; iw = i ; jw = j ; kw = k
          endif
        enddo ; enddo ; enddo
      enddo
      write(*,'(A)') ' [ERROR] Darcy: the pressure sweeps did not converge within max-iter'
      write(*,'(A,I0,A,ES12.4,A,ES12.4)') '         sweeps ', nsweep, ', max |r|/R_ref = ', rw / max( rref_max, tiny(1.0d0) ), &
        ', tol = ', obj_darcy%tol
      write(*,'(A,ES12.4,A,ES12.4,A,ES12.4,A)') '         max |r| = ', rw, ' kg/s, R_ref = ', rref_max, &
        ' kg/s, round-off floor = ', floor_max, ' kg/s'
      write(*,'(A,4I6)') '         worst cell b, i, j, k =', bw, iw, jw, kw
#ifdef USE_MPI
      call fuss_abort_in_thread ( 1 )   ! with MPI; the line below is then not reached
#endif
      error stop 1
    endif
    if ( rref_max > 0.0d0 ) then
      rel = resid_max / rref_max
    else
      rel = resid_max
    endif
    ! (the first pass of a new run's doubled first step is not logged: its
    ! pressure is discarded, the second pass writes the step's row)
    if ( mpi_is_root .and. .not. first_step_pending ) then
      file = 'OUTPUT/'//trim(FUSS_phase_prefix)//'darcy.txt'
      if ( .not. diag_started ) then
        if ( obj_sim_param%newrun ) then
          open( newunit=u, file=trim(file), status='replace', action='write', iostat=ios )
          if ( ios == 0 ) write(u,'(A)') '# iter  time  block  sweeps  resid  dp_last   (resid = max|r|/R_ref of the converged iterate; dp_last = max|dp|/p-ref of the last sweep)'
        else
          open( newunit=u, file=trim(file), status='unknown', position='append', action='write', iostat=ios )
        endif
        diag_started = .true.
      else
        open( newunit=u, file=trim(file), status='old', position='append', action='write', iostat=ios )
      endif
      if ( ios == 0 ) then
        ! every block (with more than one rank resb holds the other ranks' blocks too)
        do b = 1, domain%nb
          if ( rref_max > 0.0d0 ) then
            write(u,'(I8,ES24.16,I6,I10,2ES16.8)') domain%iter, t_end, b, nsweep, resb(b) / rref_max, dp_max
          else
            write(u,'(I8,ES24.16,I6,I10,2ES16.8)') domain%iter, t_end, b, nsweep, resb(b), dp_max
          endif
        enddo
        close(u)
      endif
      if ( mod( domain%iter, obj_io%shell_diter ) == 0 ) &
        write(*,'(A,I0,A,ES10.3,A,ES10.3)') '   [Darcy] sweeps ', nsweep, '  resid ', rel, '  dp_last ', dp_max
    endif
    !$omp end single

    ! 4. derived fields of p^(n+1): ghosts (the loop left them current),
    !    cell velocity and flux, open-face mass fluxes; the stored gas of the
    !    step, G^(n+1) = eta* p^(n+1) (eta_st = eta*, the same expression as
    !    Assemble's; under quasi-steady E carries no gas, eta_st = eta^n), and
    !    eta^(n-1) for the next step
    call Darcy_Update_Velocity( domain )
    call Open_Face_Fluxes( domain )
    if ( obj_ablation%dump_interface_flux ) call Connection_Mass_Fluxes( domain )
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      !$omp do collapse(3) schedule(static) private(i,j,k)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        if ( obj_darcy%quasi_steady ) then
          domain%blk(b)%eta_st(i,j,k) = domain%blk(b)%eta_pg(i,j,k) + wk(b)%cq(i,j,k) / domain%blk(b)%p_pg(i,j,k)
        else
          domain%blk(b)%eta_st(i,j,k) = Eta_Star( domain%blk(b)%eta_pg(i,j,k), domain%blk(b)%eta_prev(i,j,k) )
        endif
        domain%blk(b)%eta_prev(i,j,k) = domain%blk(b)%eta_pg(i,j,k)
      enddo ; enddo ; enddo
      !$omp end do
    enddo

  end subroutine Solve_Pressure


  !> One pass over the current iterate: the cell residual, the row
  !> coefficients of the line solve and the Jacobi diagonal, the reference
  !> magnitudes (max |face flux|, max(|pi V|, |storage|)).
  subroutine Assemble ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy
    use FUSS_Lib_Pyrolysis,  only: Darcy_Cell_Coeffs
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: b, i, j, k, ni, nj, nk, bd, fc, lower, upper, ii, Im, Jm, Km, Fm, Dir, m
    real(R8) :: C, E, F, Cw, Ew, s, A, q, inflow, Gw(3,3), eta_w, eps_w, rho_w, h_w, V, dt, ast, st, r_c, etas

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      ni = domain%blk(b)%dim(1) ; nj = domain%blk(b)%dim(2) ; nk = domain%blk(b)%dim(3)
      bd = obj_darcy%blk_dir(b)

      !$omp do collapse(3) schedule(static) private(i,j,k)
      do k = 1, nk ; do j = 1, nj ; do i = 1, ni
        wk(b)%res(i,j,k) = 0.0d0 ; wk(b)%dgl(i,j,k) = 0.0d0 ; wk(b)%dga(i,j,k) = 0.0d0
        wk(b)%rhs(i,j,k) = 0.0d0 ; wk(b)%lo(i,j,k)  = 0.0d0 ; wk(b)%hi(i,j,k)  = 0.0d0
        wk(b)%dgx(i,j,k) = 0.0d0 ; wk(b)%cx(:,i,j,k) = 0.0d0
      enddo ; enddo ; enddo
      !$omp end do

      ! interior faces: each thread owns whole lines of the face direction,
      ! so the two-cell scatter cannot race (Mod_Fluxes' collapse(2) pattern)
      !$omp do collapse(2) schedule(static) private(i,j,k,C,E,F) reduction(max: fmax)
      do k = 1, nk ; do j = 1, nj
        do i = 1, ni - 1
          call Face_Terms( domain%blk(b), domain%blk(b)%gam_pg, 1, i, j, k, C, E )
          F = C * ( domain%blk(b)%p_pg(i+1,j,k) - domain%blk(b)%p_pg(i,j,k) ) + E
          call Scatter( wk(b), bd, 1, i, j, k, i+1, j, k, C, E, F, &
                        domain%blk(b)%p_pg(i,j,k), domain%blk(b)%p_pg(i+1,j,k) )
          fmax = max( fmax, abs(F) )
        enddo
      enddo ; enddo
      !$omp end do

      !$omp do collapse(2) schedule(static) private(i,j,k,C,E,F) reduction(max: fmax)
      do k = 1, nk ; do i = 1, ni
        do j = 1, nj - 1
          call Face_Terms( domain%blk(b), domain%blk(b)%gam_pg, 2, i, j, k, C, E )
          F = C * ( domain%blk(b)%p_pg(i,j+1,k) - domain%blk(b)%p_pg(i,j,k) ) + E
          call Scatter( wk(b), bd, 2, i, j, k, i, j+1, k, C, E, F, &
                        domain%blk(b)%p_pg(i,j,k), domain%blk(b)%p_pg(i,j+1,k) )
          fmax = max( fmax, abs(F) )
        enddo
      enddo ; enddo
      !$omp end do

      !$omp do collapse(2) schedule(static) private(i,j,k,C,E,F) reduction(max: fmax)
      do j = 1, nj ; do i = 1, ni
        do k = 1, nk - 1
          call Face_Terms( domain%blk(b), domain%blk(b)%gam_pg, 3, i, j, k, C, E )
          F = C * ( domain%blk(b)%p_pg(i,j,k+1) - domain%blk(b)%p_pg(i,j,k) ) + E
          call Scatter( wk(b), bd, 3, i, j, k, i, j, k+1, C, E, F, &
                        domain%blk(b)%p_pg(i,j,k), domain%blk(b)%p_pg(i,j,k+1) )
          fmax = max( fmax, abs(F) )
        enddo
      enddo ; enddo
      !$omp end do
    enddo

    ! boundary faces, block by block and face by face as BC_Fluxes does: a
    ! corner cell has entries on several faces, never twice on one
    upper = 0
    do b = 1, domain%nb
      do fc = 1, 6
        lower = upper + 1
        upper = upper + domain%n_bf(b,fc)
        if ( .not. is_local_block(b) ) cycle
        bd = obj_darcy%blk_dir(b)
        !$omp do schedule(dynamic) private(ii,Im,Jm,Km,Fm,Dir,m,Cw,Ew,s,A,q,inflow,Gw,eta_w,eps_w,rho_w,h_w) reduction(max: fmax)
        do ii = lower, upper
          Im = domain%bc(ii)%i ; Jm = domain%bc(ii)%j ; Km = domain%bc(ii)%k ; Fm = domain%bc(ii)%f
          Dir = ( Fm + 1 ) / 2
          s = real( 1 - 2 * mod(Fm,2), R8 )
          if ( Darcy_Is_Open( domain%bc(ii)%type ) ) then
            q = domain%bc(ii)%pw
            m = nint( domain%blk(b)%matID(Im,Jm,Km) )
            call Darcy_Cell_Coeffs( m, q, domain%blk(b)%TO(Im,Jm,Km), domain%blk(b)%chiO(:,Im,Jm,Km), &
                                    [b, Im, Jm, Km], eta_w, Gw, eps_w, rho_w, h_w )
            call Wall_Terms( domain%blk(b), 0.5d0 * ( Tensor9( domain%blk(b)%gam_pg(:,Im,Jm,Km) ) + Gw ), &
                             Im, Jm, Km, Fm, .true., Cw, Ew, A )
          elseif ( domain%bc(ii)%type == 101 ) then
            ! block-Jacobi connection: the ghost
            ! value of the previous sweep and the interior face kernel on both
            ! blocks' data -- face metric (M + Mg)/2, face tensor from the two
            ! cells' own lagged coefficients, both tangential stencils -- so
            ! the two sides evaluate one flux and the gas mass is conserved
            q = domain%bcpg(1,domain%bc(ii)%aux)
            call Connection_Terms( domain%blk(b), domain%bc(ii), domain%bcv(domain%bc(ii)%val), domain%bcpg(:,domain%bc(ii)%aux), &
                                   domain%blk(b)%gam_pg(:,Im,Jm,Km), &
                                   domain%blk(domain%bc(ii)%bs)%gam_pg(:,domain%bc(ii)%is,domain%bc(ii)%js, &
                                   domain%bc(ii)%ks), Cw, Ew, A )
            ccon(c101(ii)) = Cw
          else
            cycle
          endif
          inflow = Cw * ( q - domain%blk(b)%p_pg(Im,Jm,Km) ) + s * Ew
          wk(b)%res(Im,Jm,Km) = wk(b)%res(Im,Jm,Km) + inflow
          wk(b)%dga(Im,Jm,Km) = wk(b)%dga(Im,Jm,Km) + Cw
          ! the face's conductance on the line diagonal whatever its direction
          ! (a face across the lines too, as Scatter's; the value beyond it
          ! from the previous sweep): line Jacobi with the full diagonal
          wk(b)%dgl(Im,Jm,Km) = wk(b)%dgl(Im,Jm,Km) + Cw
          wk(b)%rhs(Im,Jm,Km) = wk(b)%rhs(Im,Jm,Km) + Cw * q + s * Ew
          fmax = max( fmax, abs(inflow) )
        enddo
        !$omp end do
      enddo
    enddo

    ! cells: source and storage, the residual, the diagonals
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      !$omp single
      resid_blk = 0.0d0
      !$omp end single
      !$omp do collapse(3) schedule(static) private(i,j,k,V,dt,ast,st,r_c,etas) reduction(max: resid_max, resid_blk, smax, floor_max)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        V  = domain%blk(b)%vol(i,j,k)
        dt = domain%blk(b)%dtlocal(i,j,k)
        if ( obj_darcy%quasi_steady ) then
          ast = 0.0d0 ; st = 0.0d0
        else
          ! Storage of the stored gas mass G:
          ! G^(n+1) - G^n with G^n = eta_stO p^n the mass the previous solve left
          ! stored and G^(n+1) = eta* p the mass this one stores, eta* = 2 eta^n -
          ! eta^(n-1) the end-of-step coefficient extrapolated from the two
          ! lagged equation-of-state values (eta^n on the first step). The sum
          ! over steps telescopes, so the gas mass is conserved exactly, and E
          ! carries this same G (FUSS_Lib_Pyrolysis, type-2 section), so no gas
          ! mass is ever priced at the absolute h_g; G departs from the equation
          ! of state only by the O(dt^2) error of the extrapolation, re-anchored
          ! every step. Written as eta* (p - p^n) + (eta* - eta_stO) p^n: on a
          ! stationary sealed field both parts are exactly zero, so the residual
          ! is exactly zero as the stop test demands when no flux and no source
          ! exist; the literal eta* p - G^n is not (the compiler contracts it into
          ! a fused multiply-add and the rounding error of one product survives,
          ! seen: 1.4e-21 kg/s on sealed_nosource). The reference magnitude counts
          ! both terms whole.
          etas = Eta_Star( domain%blk(b)%eta_pg(i,j,k), domain%blk(b)%eta_prev(i,j,k) )
          ast  = etas * ( V / dt )
          st   = ( etas * ( domain%blk(b)%p_pg(i,j,k) - domain%blk(b)%p_pgO(i,j,k) ) &
                 + ( etas - domain%blk(b)%eta_stO(i,j,k) ) * domain%blk(b)%p_pgO(i,j,k) ) * ( V / dt )
          wk(b)%rhs(i,j,k) = wk(b)%rhs(i,j,k) + domain%blk(b)%eta_stO(i,j,k) * domain%blk(b)%p_pgO(i,j,k) * ( V / dt )
          smax = max( smax, abs( etas * domain%blk(b)%p_pg(i,j,k) * ( V / dt ) ), &
                            abs( domain%blk(b)%eta_stO(i,j,k) * domain%blk(b)%p_pgO(i,j,k) * ( V / dt ) ) )
        endif
        r_c = wk(b)%res(i,j,k) + domain%blk(b)%pi_pg(i,j,k) * V - st
        wk(b)%res(i,j,k) = r_c
        wk(b)%dgl(i,j,k) = wk(b)%dgl(i,j,k) + ast
        wk(b)%dga(i,j,k) = wk(b)%dga(i,j,k) + ast
        wk(b)%rhs(i,j,k) = wk(b)%rhs(i,j,k) + domain%blk(b)%pi_pg(i,j,k) * V
        resid_max = max( resid_max, abs(r_c) )
        resid_blk = max( resid_blk, abs(r_c) )
        smax = max( smax, abs( domain%blk(b)%pi_pg(i,j,k) * V ) )
        floor_max = max( floor_max, 64.0d0 * epsilon(1.0d0) * wk(b)%dga(i,j,k) * abs( domain%blk(b)%p_pg(i,j,k) ) )
      enddo ; enddo ; enddo
      !$omp end do
      !$omp single
      resb(b) = resid_blk
      !$omp end single
    enddo

  end subroutine Assemble


  !> One update of every local block from the assembled rows: Thomas along
  !> the lines of a line-implicit block, damped Jacobi elsewhere; then the
  !> copy p_new -> p_pg with the per-sweep change.
  subroutine Update ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy
    use FUSS_Mod_MPI,        only: is_local_block
#ifdef USE_MPI
    use FUSS_Mod_MPI,        only: mpi_size_
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: b, i, j, k, ni, nj, nk, bd, g
    real(R8) :: om

    om = obj_darcy%pseudo_vnn
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      ni = domain%blk(b)%dim(1) ; nj = domain%blk(b)%dim(2) ; nk = domain%blk(b)%dim(3)
      bd = obj_darcy%blk_dir(b)
      select case ( bd )
        case (1)
          !$omp do collapse(2) schedule(static) private(j,k)
          do k = 1, nk ; do j = 1, nj
            call Thomas_Line( domain%blk(b), wk(b), 1, j, k )
          enddo ; enddo
          !$omp end do
          if ( grp(b) == 0 ) then
            !$omp single
            call Line_Uniform_Correction( domain%blk(b), wk(b), 1 )
            !$omp end single
          endif
        case (2)
          !$omp do collapse(2) schedule(static) private(i,k)
          do k = 1, nk ; do i = 1, ni
            call Thomas_Line( domain%blk(b), wk(b), 2, i, k )
          enddo ; enddo
          !$omp end do
          if ( grp(b) == 0 ) then
            !$omp single
            call Line_Uniform_Correction( domain%blk(b), wk(b), 2 )
            !$omp end single
          endif
        case (3)
          !$omp do collapse(2) schedule(static) private(i,j)
          do j = 1, nj ; do i = 1, ni
            call Thomas_Line( domain%blk(b), wk(b), 3, i, j )
          enddo ; enddo
          !$omp end do
          if ( grp(b) == 0 ) then
            !$omp single
            call Line_Uniform_Correction( domain%blk(b), wk(b), 3 )
            !$omp end single
          endif
        case default
          !$omp do collapse(3) schedule(static) private(i,j,k)
          do k = 1, nk ; do j = 1, nj ; do i = 1, ni
            if ( wk(b)%dga(i,j,k) > 0.0d0 ) then
              domain%blk(b)%p_new(i,j,k) = domain%blk(b)%p_pg(i,j,k) + om * wk(b)%res(i,j,k) / wk(b)%dga(i,j,k)
            else
              domain%blk(b)%p_new(i,j,k) = domain%blk(b)%p_pg(i,j,k)
            endif
          enddo ; enddo ; enddo
          !$omp end do
      end select
    enddo

    ! the correction of every group, once all its blocks are solved (the
    ! copy below comes after it: the group's residual reads p_pg)
    if ( ngrp > 0 ) then
#ifdef USE_MPI
      if ( mpi_size_ > 1 ) then
        !$omp barrier
        !$omp master
        call Group_Corrections( domain )
        !$omp end master
        !$omp barrier
      else
#endif
      !$omp single
      call Group_Corrections( domain )
      !$omp end single
#ifdef USE_MPI
      endif
#endif
    endif

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      ni = domain%blk(b)%dim(1) ; nj = domain%blk(b)%dim(2) ; nk = domain%blk(b)%dim(3)
      !$omp do collapse(3) schedule(static) private(i,j,k) reduction(max: dp_max)
      do k = 1, nk ; do j = 1, nj ; do i = 1, ni
        dp_max = max( dp_max, abs( domain%blk(b)%p_new(i,j,k) - domain%blk(b)%p_pg(i,j,k) ) / obj_darcy%p_ref )
        domain%blk(b)%p_pg(i,j,k) = domain%blk(b)%p_new(i,j,k)
      enddo ; enddo ; enddo
      !$omp end do
    enddo

  end subroutine Update


  !> Thomas solve of one line of direction d at transverse indices (t1, t2):
  !> lo p(c-1) + dgl p(c) + hi p(c+1) = rhs, result into p_new.
  subroutine Thomas_Line ( blk, w, d, t1, t2 )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    implicit none
    type(FUSS_block_type), intent(inout) :: blk
    type(darcy_work_t),    intent(in)    :: w
    integer, intent(in) :: d, t1, t2
    ! Local
    integer  :: n, s, ic(3)
    real(R8) :: cp( blk%dim(d) ), rp( blk%dim(d) ), den, xnext

    n = blk%dim(d)
    call Line_Index( d, 1, t1, t2, ic )
    den = w%dgl( ic(1), ic(2), ic(3) )
    if ( den == 0.0d0 ) call Singular( ic )
    cp(1) = w%hi( ic(1), ic(2), ic(3) ) / den
    rp(1) = w%rhs( ic(1), ic(2), ic(3) ) / den
    do s = 2, n
      call Line_Index( d, s, t1, t2, ic )
      den = w%dgl( ic(1), ic(2), ic(3) ) - w%lo( ic(1), ic(2), ic(3) ) * cp(s-1)
      if ( den == 0.0d0 ) call Singular( ic )
      cp(s) = w%hi( ic(1), ic(2), ic(3) ) / den
      rp(s) = ( w%rhs( ic(1), ic(2), ic(3) ) - w%lo( ic(1), ic(2), ic(3) ) * rp(s-1) ) / den
    enddo
    call Line_Index( d, n, t1, t2, ic )
    blk%p_new( ic(1), ic(2), ic(3) ) = rp(n)
    do s = n - 1, 1, -1
      call Line_Index( d, s + 1, t1, t2, ic )
      xnext = blk%p_new( ic(1), ic(2), ic(3) )
      call Line_Index( d, s, t1, t2, ic )
      blk%p_new( ic(1), ic(2), ic(3) ) = rp(s) - cp(s) * xnext
    enddo

  contains

    subroutine Singular ( ic )
      implicit none
      integer, intent(in) :: ic(3)
      write(*,'(A)') ' [ERROR] Darcy: singular line system (a sealed, quasi-steady line has no unique pressure)'
      write(*,'(A,3I6)') '         at i, j, k =', ic
#ifdef USE_MPI
      call fuss_abort_in_thread ( 1 )   ! with MPI; the line below is then not reached
#endif
      error stop 1
    end subroutine Singular

  end subroutine Thomas_Line


  !> The additive correction of the error uniform across the lines of a
  !> line-implicit block (Hutchinson and Raithby's additive correction, in the
  !> line direction). After the Thomas solves, the residual of the full system
  !> at p_new is the cross-line coupling of the change, r = sum_cross C (p_new -
  !> p_pg)(neighbour). The correction delta(s), one value per position s
  !> along the lines, solves the line-summed system, in which the cross terms
  !> cancel: sum_t [lo delta(s-1) + (dgl - dgx) delta(s) + hi delta(s+1)] =
  !> sum_t r(s,t). On lines that carry the same data (a one-dimensional case
  !> cut into identical lines) the corrected iterate is the exact line
  !> solution, so one sweep solves the step to round-off, as the lagged-flux
  !> splitting did before the cross conductance moved onto the diagonal; on a
  !> two-dimensional block it removes line Jacobi's slowest mode. A singular
  !> summed system (no line with a fixed pressure under quasi-steady) skips
  !> the correction. Serial (inside an omp single).
  subroutine Line_Uniform_Correction ( blk, w, d )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    implicit none
    type(FUSS_block_type), intent(inout) :: blk
    type(darcy_work_t),    intent(in)    :: w
    integer, intent(in) :: d
    ! Local
    integer  :: n, s, t1, t2, n1, n2, c1, c2, ic(3), jc(3), q
    real(R8) :: Ls(blk%dim(d)), Ds(blk%dim(d)), Hs(blk%dim(d)), Rs(blk%dim(d)), cp(blk%dim(d)), rp(blk%dim(d))
    real(R8) :: den, r, dl

    n = blk%dim(d)
    c1 = merge( 2, 1, d == 1 ) ; c2 = merge( 2, 3, d == 3 )
    n1 = blk%dim(c1) ; n2 = blk%dim(c2)
    if ( n1 * n2 == 1 ) return                      ! one line: the Thomas solve is exact
    Ls = 0.0d0 ; Ds = 0.0d0 ; Hs = 0.0d0 ; Rs = 0.0d0
    do s = 1, n
      do t2 = 1, n2 ; do t1 = 1, n1
        call Line_Index( d, s, t1, t2, ic )
        r = 0.0d0
        do q = 1, 4
          if ( w%cx(q,ic(1),ic(2),ic(3)) == 0.0d0 ) cycle
          jc = ic
          select case ( q )
            case (1) ; jc(c1) = ic(c1) - 1
            case (2) ; jc(c1) = ic(c1) + 1
            case (3) ; jc(c2) = ic(c2) - 1
            case (4) ; jc(c2) = ic(c2) + 1
          end select
          r = r + w%cx(q,ic(1),ic(2),ic(3)) * ( blk%p_new(jc(1),jc(2),jc(3)) - blk%p_pg(jc(1),jc(2),jc(3)) )
        enddo
        Rs(s) = Rs(s) + r
        Ds(s) = Ds(s) + ( w%dgl(ic(1),ic(2),ic(3)) - w%dgx(ic(1),ic(2),ic(3)) )
        Ls(s) = Ls(s) + w%lo(ic(1),ic(2),ic(3))
        Hs(s) = Hs(s) + w%hi(ic(1),ic(2),ic(3))
      enddo ; enddo
    enddo
    ! Thomas on the summed line
    if ( Ds(1) == 0.0d0 ) return
    cp(1) = Hs(1) / Ds(1) ; rp(1) = Rs(1) / Ds(1)
    do s = 2, n
      den = Ds(s) - Ls(s) * cp(s-1)
      if ( den == 0.0d0 ) return
      cp(s) = Hs(s) / den
      rp(s) = ( Rs(s) - Ls(s) * rp(s-1) ) / den
    enddo
    do s = n - 1, 1, -1
      rp(s) = rp(s) - cp(s) * rp(s+1)
    enddo
    do s = 1, n
      dl = rp(s)
      if ( dl == 0.0d0 ) cycle
      do t2 = 1, n2 ; do t1 = 1, n1
        call Line_Index( d, s, t1, t2, ic )
        blk%p_new(ic(1),ic(2),ic(3)) = blk%p_new(ic(1),ic(2),ic(3)) + dl
      enddo ; enddo
    enddo

  end subroutine Line_Uniform_Correction


  !> The correction groups. Line-implicit blocks joined through 101
  !> faces share one line-uniform correction when every such face either ends both
  !> blocks' lines (the lines continue: positions follow on) or runs along both
  !> (the blocks lie side by side: the same positions), consistently over all its
  !> entries. A group's correction solves the summed system over all its blocks:
  !> a connection along the lines couples consecutive positions with its summed
  !> conductance, one across them drops out of the summed diagonal as an interior
  !> cross face does, and the change of the neighbour's pressure enters the
  !> residual through both. A lone block keeps Line_Uniform_Correction, so a
  !> single-block run is unchanged. Before, every block corrected alone and blocks
  !> coupled by block Jacobi through the ghost layer: a domain cut into blocks
  !> converged to the tolerance, not to round-off, and slowly. Every rank builds
  !> the same groups from the full bc list, and the flat layout
  !> Group_Corrections sums them in.
  subroutine Setup_Groups ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    ! Local
    integer :: nb, b, a, bb, ii, head, tail, g, da, db, sa, sb, pa, pb, dirA, sg, off, lo, nmem
    integer :: queue(domain%nb)
    logical :: ok

    nb = domain%nb
    if ( allocated(grp) ) deallocate( grp, goff, gsgn, gnpos )
    allocate( grp(nb), goff(nb), gsgn(nb), gnpos(nb) )
    grp = 0 ; goff = 0 ; gsgn = 1 ; gnpos = 0 ; ngrp = 0

    do b = 1, nb
      if ( obj_darcy%blk_dir(b) == 0 .or. grp(b) /= 0 ) cycle
      g = ngrp + 1
      grp(b) = g ; goff(b) = 0 ; gsgn(b) = 1
      queue(1) = b ; head = 1 ; tail = 1 ; ok = .true.
      do while ( head <= tail )
        a  = queue(head) ; head = head + 1
        da = obj_darcy%blk_dir(a)
        do ii = 1, domain%nbound
          if ( domain%bc(ii)%type /= 101 .or. domain%bc(ii)%b /= a ) cycle
          bb = domain%bc(ii)%bs
          db = obj_darcy%blk_dir(bb)
          if ( db == 0 ) cycle
          sa = Cell_S( domain%bc(ii)%i, domain%bc(ii)%j, domain%bc(ii)%k, da )
          sb = Cell_S( domain%bc(ii)%is, domain%bc(ii)%js, domain%bc(ii)%ks, db )
          pa = Group_Pos( domain, a, sa )
          if ( ( domain%bc(ii)%f + 1 ) / 2 == da .and. ( domain%bc(ii)%fs + 1 ) / 2 == db ) then
            ! the lines continue across the face: the partner is the next position
            dirA = merge( 1, -1, mod(domain%bc(ii)%f, 2) == 0 ) * gsgn(a)
            pb = pa + dirA
            sg = merge( dirA, -dirA, mod(domain%bc(ii)%fs, 2) == 1 )
          elseif ( ( domain%bc(ii)%f + 1 ) / 2 /= da .and. ( domain%bc(ii)%fs + 1 ) / 2 /= db ) then
            ! side by side: the same position
            pb = pa
            sg = Side_Orientation( domain, ii, da, db ) * gsgn(a)
          else
            ok = .false.                          ! ends one block's lines, runs along the other's
            cycle
          endif
          off = pb - merge( sb, domain%blk(bb)%dim(db) - sb + 1, sg > 0 )
          if ( grp(bb) == 0 ) then
            grp(bb) = g ; goff(bb) = off ; gsgn(bb) = sg
            tail = tail + 1 ; queue(tail) = bb
          elseif ( grp(bb) /= g .or. goff(bb) /= off .or. gsgn(bb) /= sg ) then
            ok = .false.
          endif
        enddo
      enddo
      nmem = count( grp == g )
      if ( .not. ok .or. nmem < 2 ) then
        where ( grp == g ) grp = 0                ! each keeps its own correction
        cycle
      endif
      lo = huge(1)
      do a = 1, nb
        if ( grp(a) == g ) lo = min( lo, goff(a) )
      enddo
      do a = 1, nb
        if ( grp(a) /= g ) cycle
        goff(a) = goff(a) - lo
        gnpos(g) = max( gnpos(g), goff(a) + domain%blk(a)%dim( obj_darcy%blk_dir(a) ) )
      enddo
      ngrp = g
    enddo

    ! the flat layout of the summed systems: the blocks of the groups, then the
    ! connections inside a group, in bc order; the corrections group by group
    if ( allocated(gpart) ) deallocate( gpart, gconn, gdoff )
    allocate( gpart(nb), gconn(max(domain%nbound, 1)), gdoff(max(ngrp, 1)) )
    gpart = -1 ; gconn = -1 ; gdoff = 0
    ! the ordinal of every 101 entry among them, ccon's index
    if ( allocated(c101) ) deallocate( c101 )
    allocate( c101(max(domain%nbound, 1)) )
    c101 = 0 ; n101 = 0
    do ii = 1, domain%nbound
      if ( domain%bc(ii)%type /= 101 ) cycle
      n101 = n101 + 1
      c101(ii) = n101
    enddo
    glen = 0
    do b = 1, nb
      if ( grp(b) == 0 ) cycle
      gpart(b) = glen
      glen = glen + 4 * domain%blk(b)%dim( obj_darcy%blk_dir(b) )
    enddo
    do ii = 1, domain%nbound
      if ( domain%bc(ii)%type /= 101 ) cycle
      if ( grp(domain%bc(ii)%b) == 0 .or. grp(domain%bc(ii)%b) /= grp(domain%bc(ii)%bs) ) cycle
      gconn(ii) = glen
      glen = glen + 2
    enddo
    ndl = 0
    do g = 1, ngrp
      gdoff(g) = ndl
      ndl = ndl + gnpos(g)
    enddo

  end subroutine Setup_Groups


  !> +1 when the partner's line position grows with this block's along a side-by-
  !> side 101 face (from two of its entries), -1 when it falls; +1 for one entry.
  integer function Side_Orientation ( domain, ii, da, db ) result ( o )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer, intent(in) :: ii, da, db
    ! Local
    integer :: jj, sa0, sb0, sa, sb

    o = 1
    sa0 = Cell_S( domain%bc(ii)%i, domain%bc(ii)%j, domain%bc(ii)%k, da )
    sb0 = Cell_S( domain%bc(ii)%is, domain%bc(ii)%js, domain%bc(ii)%ks, db )
    do jj = 1, domain%nbound
      if ( domain%bc(jj)%type /= 101 .or. domain%bc(jj)%b /= domain%bc(ii)%b .or. domain%bc(jj)%f /= domain%bc(ii)%f &
           .or. domain%bc(jj)%bs /= domain%bc(ii)%bs ) cycle
      sa = Cell_S( domain%bc(jj)%i, domain%bc(jj)%j, domain%bc(jj)%k, da )
      if ( sa == sa0 ) cycle
      sb = Cell_S( domain%bc(jj)%is, domain%bc(jj)%js, domain%bc(jj)%ks, db )
      o = merge( 1, -1, ( sb - sb0 ) * ( sa - sa0 ) > 0 )
      return
    enddo

  end function Side_Orientation


  !> The group position of line position s of block b.
  integer function Group_Pos ( domain, b, s ) result ( pos )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer, intent(in) :: b, s
    if ( gsgn(b) > 0 ) then
      pos = goff(b) + s
    else
      pos = goff(b) + domain%blk(b)%dim( obj_darcy%blk_dir(b) ) - s + 1
    endif
  end function Group_Pos


  !> Index of cell (i, j, k) along direction d.
  pure integer function Cell_S ( i, j, k, d ) result ( s )
    implicit none
    integer, intent(in) :: i, j, k, d
    select case ( d )
      case (1) ; s = i
      case (2) ; s = j
      case default ; s = k
    end select
  end function Cell_S


  !> Line_Uniform_Correction over the blocks of every group (Setup_Groups), after
  !> every block's line solves, before the copy. Serial (inside an omp single, or on
  !> the master thread with more than one rank). The summed system of a group is
  !> assembled from per-block partial sums -- each block's cells, line position by
  !> line position -- and the connections' (conductance, pressure change), in one
  !> flat array laid out by Setup_Groups; with more than one rank each rank fills its
  !> own blocks and connections, root receives the sum (every slot has one writer, so
  !> the sum is exact), solves every group and sends the corrections back. One
  !> rank runs the same arithmetic in the same order, so the result is
  !> the same at any rank count; where no two blocks of a group share a line position
  !> (blocks in a row) it is also the old running sum's, bit for bit.
  subroutine Group_Corrections ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy
    use FUSS_Mod_MPI,        only: is_local_block, mpi_is_root
#ifdef USE_MPI
    use FUSS_Mod_MPI,        only: mpi_size_, mpi_reduce_sum_r8_array, mpi_bcast_real_array
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: b, bb, d, n, s, t1, t2, n1, n2, c1, c2, q, ic(3), jc(3), ii, o, g
    real(R8) :: r, dl
    real(R8), allocatable :: flat(:), delta(:)

    allocate( flat(max(glen, 1)), delta(max(ndl, 1)) )
    flat = 0.0d0 ; delta = 0.0d0

    ! this rank's blocks: at every line position, the sums over the lines' cells
    do b = 1, domain%nb
      if ( grp(b) == 0 .or. .not. is_local_block(b) ) cycle
      d  = obj_darcy%blk_dir(b)
      n  = domain%blk(b)%dim(d)
      c1 = merge( 2, 1, d == 1 ) ; c2 = merge( 2, 3, d == 3 )
      n1 = domain%blk(b)%dim(c1) ; n2 = domain%blk(b)%dim(c2)
      do s = 1, n
        o = gpart(b) + 4 * (s - 1)
        do t2 = 1, n2 ; do t1 = 1, n1
          call Line_Index( d, s, t1, t2, ic )
          r = 0.0d0
          do q = 1, 4
            if ( wk(b)%cx(q,ic(1),ic(2),ic(3)) == 0.0d0 ) cycle
            jc = ic
            select case ( q )
              case (1) ; jc(c1) = ic(c1) - 1
              case (2) ; jc(c1) = ic(c1) + 1
              case (3) ; jc(c2) = ic(c2) - 1
              case (4) ; jc(c2) = ic(c2) + 1
            end select
            r = r + wk(b)%cx(q,ic(1),ic(2),ic(3)) &
                  * ( domain%blk(b)%p_new(jc(1),jc(2),jc(3)) - domain%blk(b)%p_pg(jc(1),jc(2),jc(3)) )
          enddo
          flat(o+1) = flat(o+1) + r
          flat(o+2) = flat(o+2) + ( wk(b)%dgl(ic(1),ic(2),ic(3)) - wk(b)%dgx(ic(1),ic(2),ic(3)) )
          flat(o+3) = flat(o+3) + wk(b)%lo(ic(1),ic(2),ic(3))
          flat(o+4) = flat(o+4) + wk(b)%hi(ic(1),ic(2),ic(3))
        enddo ; enddo
      enddo
    enddo
    ! this rank's connections: the conductance on the receiving block's rank (Assemble's
    ! row), the change of the source cell's pressure on the source block's
    do ii = 1, domain%nbound
      if ( gconn(ii) < 0 ) cycle
      if ( is_local_block( domain%bc(ii)%b ) ) flat(gconn(ii)+1) = ccon(c101(ii))
      bb = domain%bc(ii)%bs
      if ( is_local_block(bb) ) &
        flat(gconn(ii)+2) = domain%blk(bb)%p_new(domain%bc(ii)%is,domain%bc(ii)%js,domain%bc(ii)%ks) &
                          - domain%blk(bb)%p_pg(domain%bc(ii)%is,domain%bc(ii)%js,domain%bc(ii)%ks)
    enddo

#ifdef USE_MPI
    if ( mpi_size_ > 1 ) call mpi_reduce_sum_r8_array ( flat, max(glen, 1) )
#endif
    if ( mpi_is_root ) then
      do g = 1, ngrp
        call Group_Solve ( domain, g, flat, delta(gdoff(g)+1 : gdoff(g)+gnpos(g)) )
      enddo
    endif
#ifdef USE_MPI
    if ( mpi_size_ > 1 ) call mpi_bcast_real_array ( delta, max(ndl, 1) )
#endif

    ! this rank's blocks take their positions' corrections
    do b = 1, domain%nb
      if ( grp(b) == 0 .or. .not. is_local_block(b) ) cycle
      g  = grp(b)
      d  = obj_darcy%blk_dir(b)
      n  = domain%blk(b)%dim(d)
      c1 = merge( 2, 1, d == 1 ) ; c2 = merge( 2, 3, d == 3 )
      n1 = domain%blk(b)%dim(c1) ; n2 = domain%blk(b)%dim(c2)
      do s = 1, n
        dl = delta( gdoff(g) + Group_Pos( domain, b, s ) )
        if ( dl == 0.0d0 ) cycle
        do t2 = 1, n2 ; do t1 = 1, n1
          call Line_Index( d, s, t1, t2, ic )
          domain%blk(b)%p_new(ic(1),ic(2),ic(3)) = domain%blk(b)%p_new(ic(1),ic(2),ic(3)) + dl
        enddo ; enddo
      enddo
    enddo

    deallocate( flat, delta )

  end subroutine Group_Corrections


  !> Group g's summed system from the flat partial sums (Group_Corrections), in the
  !> fixed order -- the group's blocks in turn, then its connections in bc order --
  !> and its Thomas solve: dl = the correction of every group position; 0 where the
  !> summed system is singular (no correction, as before).
  subroutine Group_Solve ( domain, g, flat, dl )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer,  intent(in)  :: g
    real(R8), intent(in)  :: flat(:)
    real(R8), intent(out) :: dl(:)
    ! Local
    integer  :: b, bb, n, s, ip, ipb, ii, np, o, c
    real(R8) :: den
    real(R8), allocatable :: sL(:), sD(:), sH(:), sR(:), cp(:), rp(:)

    np = gnpos(g)
    dl = 0.0d0
    allocate( sL(np), sD(np), sH(np), sR(np), cp(np), rp(np) )
    sL = 0.0d0 ; sD = 0.0d0 ; sH = 0.0d0 ; sR = 0.0d0
    do b = 1, domain%nb
      if ( grp(b) /= g ) cycle
      n = domain%blk(b)%dim( obj_darcy%blk_dir(b) )
      do s = 1, n
        ip = Group_Pos( domain, b, s )
        o  = gpart(b) + 4 * (s - 1)
        sR(ip) = sR(ip) + flat(o+1)
        sD(ip) = sD(ip) + flat(o+2)
        if ( gsgn(b) > 0 ) then
          sL(ip) = sL(ip) + flat(o+3) ; sH(ip) = sH(ip) + flat(o+4)
        else
          sL(ip) = sL(ip) + flat(o+4) ; sH(ip) = sH(ip) + flat(o+3)
        endif
      enddo
    enddo
    ! the group's own connections
    do ii = 1, domain%nbound
      if ( gconn(ii) < 0 ) cycle
      b = domain%bc(ii)%b ; bb = domain%bc(ii)%bs
      if ( grp(b) /= g ) cycle
      c   = gconn(ii)
      ip  = Group_Pos( domain, b,  Cell_S( domain%bc(ii)%i,  domain%bc(ii)%j,  domain%bc(ii)%k,  obj_darcy%blk_dir(b) ) )
      ipb = Group_Pos( domain, bb, Cell_S( domain%bc(ii)%is, domain%bc(ii)%js, domain%bc(ii)%ks, obj_darcy%blk_dir(bb) ) )
      sR(ip) = sR(ip) + flat(c+1) * flat(c+2)
      if ( ipb == ip ) then
        sD(ip) = sD(ip) - flat(c+1)
      elseif ( ipb == ip + 1 ) then
        sH(ip) = sH(ip) - flat(c+1)
      elseif ( ipb == ip - 1 ) then
        sL(ip) = sL(ip) - flat(c+1)
      endif
    enddo
    ! Thomas on the group's summed line; a singular system skips the correction
    if ( sD(1) == 0.0d0 ) return
    cp(1) = sH(1) / sD(1) ; rp(1) = sR(1) / sD(1)
    do ip = 2, np
      den = sD(ip) - sL(ip) * cp(ip-1)
      if ( den == 0.0d0 ) return
      cp(ip) = sH(ip) / den
      rp(ip) = ( sR(ip) - sL(ip) * rp(ip-1) ) / den
    enddo
    do ip = np - 1, 1, -1
      rp(ip) = rp(ip) - cp(ip) * rp(ip+1)
    enddo
    dl(1:np) = rp(1:np)

  end subroutine Group_Solve


  !> Cell (i,j,k) of position s along direction d at transverse (t1, t2):
  !> d = 1: (s, t1, t2); d = 2: (t1, s, t2); d = 3: (t1, t2, s).
  pure subroutine Line_Index ( d, s, t1, t2, ic )
    implicit none
    integer, intent(in)  :: d, s, t1, t2
    integer, intent(out) :: ic(3)
    select case ( d )
      case (1) ; ic = [ s, t1, t2 ]
      case (2) ; ic = [ t1, s, t2 ]
      case default ; ic = [ t1, t2, s ]
    end select
  end subroutine Line_Index


  ! ---------------------------------------------------------------------------
  !  face helpers
  ! ---------------------------------------------------------------------------

  !> (9) row-major <-> 3x3
  pure function Tensor9 ( v ) result ( T )
    implicit none
    real(R8), intent(in) :: v(9)
    real(R8) :: T(3,3)
    integer :: a, c
    do a = 1, 3
      do c = 1, 3
        T(a,c) = v( 3*(a-1) + c )
      enddo
    enddo
  end function Tensor9

  pure function Pack9 ( T ) result ( v )
    implicit none
    real(R8), intent(in) :: T(3,3)
    real(R8) :: v(9)
    integer :: a, c
    do a = 1, 3
      do c = 1, 3
        v( 3*(a-1) + c ) = T(a,c)
      enddo
    enddo
  end function Pack9


  !> C and E of the interior face of direction d between cell (i,j,k) and
  !> its +d neighbour, with the face tensor (gsrc(c) + gsrc(c+d))/2 and the
  !> 10-point stencil of Fluxes_blk.
  subroutine Face_Terms ( blk, gsrc, d, i, j, k, C, E )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    use FUSS_Lib_Diffusive_Tensor, only: Darcy_Face
    implicit none
    type(FUSS_block_type), intent(in) :: blk
    real(R8), intent(in)  :: gsrc(:,:,:,:)
    integer,  intent(in)  :: d, i, j, k
    real(R8), intent(out) :: C, E
    ! Local
    real(R8) :: Gf(3,3)

    select case ( d )
      case (1)
        Gf = 0.5d0 * ( Tensor9( gsrc(:,i,j,k) ) + Tensor9( gsrc(:,i+1,j,k) ) )
        call Darcy_Face( Gf, blk%dir(1)%f(i,j,k)%n, blk%dir(1)%f(i,j,k)%A, &
                         blk%p_pg(i,j-1,k), blk%p_pg(i,j+1,k), blk%p_pg(i+1,j-1,k), blk%p_pg(i+1,j+1,k), &
                         blk%p_pg(i,j,k-1), blk%p_pg(i,j,k+1), blk%p_pg(i+1,j,k-1), blk%p_pg(i+1,j,k+1), &
                         blk%M(i,j,k)%c, blk%M(i+1,j,k)%c, 1, 2, 3, C, E )
      case (2)
        Gf = 0.5d0 * ( Tensor9( gsrc(:,i,j,k) ) + Tensor9( gsrc(:,i,j+1,k) ) )
        call Darcy_Face( Gf, blk%dir(2)%f(i,j,k)%n, blk%dir(2)%f(i,j,k)%A, &
                         blk%p_pg(i-1,j,k), blk%p_pg(i+1,j,k), blk%p_pg(i-1,j+1,k), blk%p_pg(i+1,j+1,k), &
                         blk%p_pg(i,j,k-1), blk%p_pg(i,j,k+1), blk%p_pg(i,j+1,k-1), blk%p_pg(i,j+1,k+1), &
                         blk%M(i,j,k)%c, blk%M(i,j+1,k)%c, 2, 1, 3, C, E )
      case default
        Gf = 0.5d0 * ( Tensor9( gsrc(:,i,j,k) ) + Tensor9( gsrc(:,i,j,k+1) ) )
        call Darcy_Face( Gf, blk%dir(3)%f(i,j,k)%n, blk%dir(3)%f(i,j,k)%A, &
                         blk%p_pg(i-1,j,k), blk%p_pg(i+1,j,k), blk%p_pg(i-1,j,k+1), blk%p_pg(i+1,j,k+1), &
                         blk%p_pg(i,j-1,k), blk%p_pg(i,j+1,k), blk%p_pg(i,j-1,k+1), blk%p_pg(i,j+1,k+1), &
                         blk%M(i,j,k)%c, blk%M(i,j,k+1)%c, 3, 1, 2, C, E )
    end select

  end subroutine Face_Terms


  !> Cw, E and the area of the boundary face Fm of cell (Im,Jm,Km) with the
  !> face tensor Gf: half-cell distance for a wall (the Dirichlet closure),
  !> full-cell distance for a connection ghost. The tangential
  !> differences are the cell row's central differences (positive sense).
  subroutine Wall_Terms ( blk, Gf, Im, Jm, Km, Fm, half, Cw, E, A )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    use FUSS_Lib_BC_Fluxes,        only: Face_Index
    use FUSS_Lib_Diffusive_Tensor, only: Darcy_Boundary_Face
    implicit none
    type(FUSS_block_type), intent(in) :: blk
    real(R8), intent(in)  :: Gf(3,3)
    integer,  intent(in)  :: Im, Jm, Km, Fm
    logical,  intent(in)  :: half
    real(R8), intent(out) :: Cw, E, A
    ! Local
    integer  :: Dir, Fi, Fj, Fk
    real(R8) :: Gt(3), n(3)

    call Face_Index( Fm, Dir, Im, Jm, Km, Fi, Fj, Fk )
    n = blk%dir(Dir)%f(Fi,Fj,Fk)%n
    A = blk%dir(Dir)%f(Fi,Fj,Fk)%A
    Gt(1) = 0.5d0 * ( blk%p_pg(Im+1,Jm,Km) - blk%p_pg(Im-1,Jm,Km) )
    Gt(2) = 0.5d0 * ( blk%p_pg(Im,Jm+1,Km) - blk%p_pg(Im,Jm-1,Km) )
    Gt(3) = 0.5d0 * ( blk%p_pg(Im,Jm,Km+1) - blk%p_pg(Im,Jm,Km-1) )
    call Darcy_Boundary_Face( Gf, n, A, blk%M(Im,Jm,Km)%c, Gt, Dir, Cw, E )
    if ( .not. half ) Cw = 0.5d0 * Cw

  end subroutine Wall_Terms


  !> C and E of the block-connection (101) face of bc entry bcf: the interior
  !> kernel Darcy_Face with the face metric
  !> (M + Mg)/2 -- Mg the neighbour cell's, bcf%Mg1 --, the face tensor
  !> (gloc + gnb)/2 of the two cells' own coefficients and the tangential pairs
  !> of both sides (this cell's row and the source block's, pgf(3:6), the ghost
  !> pressure stencil of the record's row, as BC_Connection reads Tg(3:6)); the inflow into the cell is C (pg(1) - p) +
  !> s E, s = +1 on a high face. Both blocks evaluate the same expression, so
  !> the face conserves what it carries. An earlier version of the row used this
  !> cell's metric alone at a full-cell distance and the neighbour's tensor
  !> re-evaluated at its ghost state: on unequal spacing the two sides'
  !> conductances differed (by the spacing ratio at R5's dx2/dx1 = 4).
  subroutine Connection_Terms ( blk, bcf, bvf, pgf, gloc, gnb, C, E, A )
    use FUSS_Advanced_Types_m,     only: FUSS_block_type, FUSS_bc_type, bc_val_type
    use FUSS_Lib_BC_Fluxes,        only: Face_Index
    use FUSS_Lib_Diffusive_Tensor, only: Darcy_Face
    implicit none
    type(FUSS_block_type), intent(in) :: blk
    type(FUSS_bc_type),    intent(in) :: bcf
    type(bc_val_type),     intent(in) :: bvf     ! the record's row of the values (domain%bcv): the ghost metric
    real(R8), intent(in)  :: pgf(6)
    real(R8), intent(in)  :: gloc(9), gnb(9)
    real(R8), intent(out) :: C, E, A
    ! Local
    integer  :: Dir, Fi, Fj, Fk, Im, Jm, Km, bb, cc
    real(R8) :: n(3), Gf(3,3), lb(2), lc(2)

    Im = bcf%i ; Jm = bcf%j ; Km = bcf%k
    call Face_Index( bcf%f, Dir, Im, Jm, Km, Fi, Fj, Fk )
    n = blk%dir(Dir)%f(Fi,Fj,Fk)%n
    A = blk%dir(Dir)%f(Fi,Fj,Fk)%A
    select case ( Dir )
      case (1)
        bb = 2 ; cc = 3
        lb = [ blk%p_pg(Im,Jm-1,Km), blk%p_pg(Im,Jm+1,Km) ]
        lc = [ blk%p_pg(Im,Jm,Km-1), blk%p_pg(Im,Jm,Km+1) ]
      case (2)
        bb = 1 ; cc = 3
        lb = [ blk%p_pg(Im-1,Jm,Km), blk%p_pg(Im+1,Jm,Km) ]
        lc = [ blk%p_pg(Im,Jm,Km-1), blk%p_pg(Im,Jm,Km+1) ]
      case default
        bb = 1 ; cc = 2
        lb = [ blk%p_pg(Im-1,Jm,Km), blk%p_pg(Im+1,Jm,Km) ]
        lc = [ blk%p_pg(Im,Jm-1,Km), blk%p_pg(Im,Jm+1,Km) ]
    end select
    Gf = 0.5d0 * ( Tensor9( gloc ) + Tensor9( gnb ) )
    call Darcy_Face( Gf, n, A, lb(1), lb(2), pgf(3), pgf(4), lc(1), lc(2), pgf(5), pgf(6), &
                     blk%M(Im,Jm,Km)%c, bvf%Mg1%c, Dir, bb, cc, C, E )

  end subroutine Connection_Terms


  !> TEST ONLY (dump-interface-flux): the gas mass flow [kg/s]
  !> into the cell through every 101 face from the converged p^(n+1) and its
  !> ghosts, the expression of Assemble's connection row.
  subroutine Connection_Mass_Fluxes ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: ii, b, Im, Jm, Km
    real(R8) :: Cw, Ew, A, s

    !$omp do schedule(dynamic) private(ii,b,Im,Jm,Km,Cw,Ew,A,s)
    do ii = 1, domain%nbound
      if ( domain%bc(ii)%type /= 101 ) cycle
      b = domain%bc(ii)%b
      if ( .not. is_local_block(b) ) cycle
      Im = domain%bc(ii)%i ; Jm = domain%bc(ii)%j ; Km = domain%bc(ii)%k
      s = real( 1 - 2 * mod(domain%bc(ii)%f,2), R8 )
      call Connection_Terms( domain%blk(b), domain%bc(ii), domain%bcv(domain%bc(ii)%val), domain%bcpg(:,domain%bc(ii)%aux), &
                             domain%blk(b)%gam_pg(:,Im,Jm,Km), &
                             domain%blk(domain%bc(ii)%bs)%gam_pg(:,domain%bc(ii)%is,domain%bc(ii)%js, &
                             domain%bc(ii)%ks), Cw, Ew, A )
      domain%bcc(domain%bc(ii)%aux)%qm_if = Cw * ( domain%bcpg(1,domain%bc(ii)%aux) - domain%blk(b)%p_pg(Im,Jm,Km) ) + s * Ew
    enddo
    !$omp end do

  end subroutine Connection_Mass_Fluxes


  !> Scatter of an interior face (lower cell L, upper cell R; F = C (pR - pL)
  !> + E) into the rows: the residual and the Jacobi diagonal always; the line
  !> direction gets its conductance on the diagonal and off-diagonals with the
  !> tangential part E lagged. A face ACROSS the lines puts its conductance on
  !> the diagonal too and only the neighbour's part, C p_neighbour +- E of the
  !> current iterate, on the right-hand side: line Jacobi with the full
  !> diagonal, whose fixed point is the same system. The whole flux on the
  !> right-hand side (as first built) left the diagonal without the cross
  !> conductance, and the sweeps diverged once the storage V/dt fell below it
  !> -- a 2-D slab with its open face on top, at any time step.
  subroutine Scatter ( w, bd, dd, iL, jL, kL, iR, jR, kR, C, E, F, pL, pR )
    implicit none
    type(darcy_work_t), intent(inout) :: w
    integer,  intent(in) :: bd, dd          ! the block's line direction (0: none) and the face's
    integer,  intent(in) :: iL, jL, kL, iR, jR, kR
    real(R8), intent(in) :: C, E, F, pL, pR
    ! Local
    logical :: implicit_line
    integer :: q

    implicit_line = ( bd == dd )

    w%res(iL,jL,kL) = w%res(iL,jL,kL) + F
    w%res(iR,jR,kR) = w%res(iR,jR,kR) - F
    w%dga(iL,jL,kL) = w%dga(iL,jL,kL) + C
    w%dga(iR,jR,kR) = w%dga(iR,jR,kR) + C
    if ( implicit_line ) then
      w%dgl(iL,jL,kL) = w%dgl(iL,jL,kL) + C
      w%dgl(iR,jR,kR) = w%dgl(iR,jR,kR) + C
      w%hi(iL,jL,kL)  = - C
      w%lo(iR,jR,kR)  = - C
      w%rhs(iL,jL,kL) = w%rhs(iL,jL,kL) + E
      w%rhs(iR,jR,kR) = w%rhs(iR,jR,kR) - E
    else
      w%dgl(iL,jL,kL) = w%dgl(iL,jL,kL) + C
      w%dgl(iR,jR,kR) = w%dgl(iR,jR,kR) + C
      w%rhs(iL,jL,kL) = w%rhs(iL,jL,kL) + ( C * pR + E )
      w%rhs(iR,jR,kR) = w%rhs(iR,jR,kR) + ( C * pL - E )
      if ( bd >= 1 .and. bd <= 3 ) then
        ! for the line-uniform correction (Line_Uniform_Correction): slot 1/2
        ! the first cross direction (lower, upper neighbour), 3/4 the second
        q = 3
        if ( dd == merge( 2, 1, bd == 1 ) ) q = 1
        w%dgx(iL,jL,kL) = w%dgx(iL,jL,kL) + C
        w%dgx(iR,jR,kR) = w%dgx(iR,jR,kR) + C
        w%cx(q+1,iL,jL,kL) = C          ! cell L's upper neighbour along dd is R
        w%cx(q,iR,jR,kR)   = C          ! cell R's lower neighbour along dd is L
      endif
    endif

  end subroutine Scatter


  ! ---------------------------------------------------------------------------
  !  derived fields
  ! ---------------------------------------------------------------------------

  !> Cell gas velocity u = -(K/(mu eps)) grad p = -Gamma grad p / (eta p)
  !> (eps rho_g = eta p) and the mass-flux magnitude |Gamma grad p| into
  !> mdot_pg, from central differences of p (ghosts current) and the cell
  !> metric. Inside or outside a parallel region.
  subroutine Darcy_Update_Velocity ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Global_m, only: ndir
    use FUSS_Mod_MPI,  only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: b, i, j, k
    real(R8) :: G(3), grad(3), flux(3), den

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      !$omp do collapse(3) schedule(static) private(i,j,k,G,grad,flux,den)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        G(1) = 0.5d0 * ( domain%blk(b)%p_pg(i+1,j,k) - domain%blk(b)%p_pg(i-1,j,k) )
        G(2) = 0.5d0 * ( domain%blk(b)%p_pg(i,j+1,k) - domain%blk(b)%p_pg(i,j-1,k) )
        G(3) = 0.5d0 * ( domain%blk(b)%p_pg(i,j,k+1) - domain%blk(b)%p_pg(i,j,k-1) )
        if ( ndir == 2 ) G(3) = 0.0d0
        grad = matmul( G, domain%blk(b)%M(i,j,k)%c )
        flux = - matmul( Tensor9( domain%blk(b)%gam_pg(:,i,j,k) ), grad )
        domain%blk(b)%mdot_pg(i,j,k) = norm2( flux )
        den = domain%blk(b)%eta_pg(i,j,k) * domain%blk(b)%p_pg(i,j,k)
        if ( den > 0.0d0 ) then
          domain%blk(b)%u_pg(:,i,j,k) = flux / den
        else
          domain%blk(b)%u_pg(:,i,j,k) = 0.0d0
        endif
      enddo ; enddo ; enddo
      !$omp end do
    enddo

  end subroutine Darcy_Update_Velocity


  !> Mass flux leaving through every open face (bc%mdot_pg, kg/m2/s, outward
  !> positive) from the converged p: the quantity the surface balance consumes.
  subroutine Open_Face_Fluxes ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Lib_Pyrolysis, only: Darcy_Cell_Coeffs
    use FUSS_Mod_MPI,       only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: ii, i, b, Im, Jm, Km, Fm, m
    real(R8) :: Cw, Ew, s, A, q, inflow, Gw(3,3), eta_w, eps_w, rho_w, h_w

    !$omp do schedule(dynamic) private(ii,i,b,Im,Jm,Km,Fm,m,Cw,Ew,s,A,q,inflow,Gw,eta_w,eps_w,rho_w,h_w)
    do ii = 1, domain%n_local_bc
      i = domain%local_bc_idx(ii)
      if ( .not. Darcy_Is_Open( domain%bc(i)%type ) ) cycle
      b = domain%bc(i)%b
      if ( .not. is_local_block(b) ) cycle
      Im = domain%bc(i)%i ; Jm = domain%bc(i)%j ; Km = domain%bc(i)%k ; Fm = domain%bc(i)%f
      s = real( 1 - 2 * mod(Fm,2), R8 )
      q = domain%bc(i)%pw
      m = nint( domain%blk(b)%matID(Im,Jm,Km) )
      call Darcy_Cell_Coeffs( m, q, domain%blk(b)%TO(Im,Jm,Km), domain%blk(b)%chiO(:,Im,Jm,Km), &
                              [b, Im, Jm, Km], eta_w, Gw, eps_w, rho_w, h_w )
      call Wall_Terms( domain%blk(b), 0.5d0 * ( Tensor9( domain%blk(b)%gam_pg(:,Im,Jm,Km) ) + Gw ), &
                       Im, Jm, Km, Fm, .true., Cw, Ew, A )
      inflow = Cw * ( q - domain%blk(b)%p_pg(Im,Jm,Km) ) + s * Ew
      domain%bc(i)%mdot_pg = - inflow / A
    enddo

  end subroutine Open_Face_Fluxes


  !> The gas-enthalpy flux of the energy equation under type 2 (
  !> PATO's fvc::laplacian(GammaHg, p)): + div(h_g Gamma grad p) added to
  !> blk%R with the convention of Diffusive_Flux (Res1 -= Flux, Res2 += Flux),
  !> the face tensor (g_L + g_R)/2 with g = h_g(p^(n+1), T_stage) Gamma^n; on
  !> an open face h_g(p_w, T_wall) times the pressure solve's face mass flux
  !> (T_wall from the face's BC routine, bcv%Tw_face). Called by Pyrolysis_Stage in place of the type-1 line
  !> integral, after BC_Fluxes, inside the parallel region. bc%edot_pg records
  !> the enthalpy flux leaving each open face for the energy budget.
  subroutine Darcy_Energy_Flux ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Lib_Pyrolysis, only: Darcy_Cell_Coeffs, Gas_State
    use FUSS_Mod_MPI,       only: is_local_block
#ifdef USE_MPI
    use FUSS_Mod_MPI,       only: mpi_size_
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: b, i, j, k, ni, nj, nk, fc, lower, upper, ii, Im, Jm, Km, Fm, m
    real(R8) :: C, E, F, Cw, Ew, s, A, q, inflow, Gw(3,3), eta_w, eps_w, rho_w, h_w, W, h, mu, Gf(3,3), Tf

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      ni = domain%blk(b)%dim(1) ; nj = domain%blk(b)%dim(2) ; nk = domain%blk(b)%dim(3)

      !$omp do collapse(3) schedule(static) private(i,j,k,m,W,h,mu)
      do k = 1, nk ; do j = 1, nj ; do i = 1, ni
        m = nint( domain%blk(b)%matID(i,j,k) )
        call Gas_State( m, domain%blk(b)%p_pg(i,j,k), domain%blk(b)%T(i,j,k), W, h, mu, [b, i, j, k] )
        wk(b)%g(:,i,j,k) = h * domain%blk(b)%gam_pg(:,i,j,k)
      enddo ; enddo ; enddo
      !$omp end do

      !$omp do collapse(2) schedule(static) private(i,j,k,C,E,F)
      do k = 1, nk ; do j = 1, nj
        do i = 1, ni - 1
          call Face_Terms( domain%blk(b), wk(b)%g, 1, i, j, k, C, E )
          F = C * ( domain%blk(b)%p_pg(i+1,j,k) - domain%blk(b)%p_pg(i,j,k) ) + E
          domain%blk(b)%R(i,j,k)   = domain%blk(b)%R(i,j,k)   - F
          domain%blk(b)%R(i+1,j,k) = domain%blk(b)%R(i+1,j,k) + F
        enddo
      enddo ; enddo
      !$omp end do

      !$omp do collapse(2) schedule(static) private(i,j,k,C,E,F)
      do k = 1, nk ; do i = 1, ni
        do j = 1, nj - 1
          call Face_Terms( domain%blk(b), wk(b)%g, 2, i, j, k, C, E )
          F = C * ( domain%blk(b)%p_pg(i,j+1,k) - domain%blk(b)%p_pg(i,j,k) ) + E
          domain%blk(b)%R(i,j,k)   = domain%blk(b)%R(i,j,k)   - F
          domain%blk(b)%R(i,j+1,k) = domain%blk(b)%R(i,j+1,k) + F
        enddo
      enddo ; enddo
      !$omp end do

      !$omp do collapse(2) schedule(static) private(i,j,k,C,E,F)
      do j = 1, nj ; do i = 1, ni
        do k = 1, nk - 1
          call Face_Terms( domain%blk(b), wk(b)%g, 3, i, j, k, C, E )
          F = C * ( domain%blk(b)%p_pg(i,j,k+1) - domain%blk(b)%p_pg(i,j,k) ) + E
          domain%blk(b)%R(i,j,k)   = domain%blk(b)%R(i,j,k)   - F
          domain%blk(b)%R(i,j,k+1) = domain%blk(b)%R(i,j,k+1) + F
        enddo
      enddo ; enddo
      !$omp end do
    enddo

#ifdef USE_MPI
    ! the neighbours' h_g Gamma of this stage across the ranks,
    ! for the connection rows below
    if ( mpi_size_ > 1 ) then
      !$omp barrier
      !$omp master
      call Exchange_G_Halo ( domain )
      !$omp end master
      !$omp barrier
    endif
#endif

    upper = 0
    do b = 1, domain%nb
      do fc = 1, 6
        lower = upper + 1
        upper = upper + domain%n_bf(b,fc)
        if ( .not. is_local_block(b) ) cycle
        !$omp do schedule(dynamic) private(ii,Im,Jm,Km,Fm,m,Cw,Ew,s,A,q,inflow,Gw,eta_w,eps_w,rho_w,h_w,W,h,mu,Gf,Tf)
        do ii = lower, upper
          Im = domain%bc(ii)%i ; Jm = domain%bc(ii)%j ; Km = domain%bc(ii)%k ; Fm = domain%bc(ii)%f
          s = real( 1 - 2 * mod(Fm,2), R8 )
          if ( Darcy_Is_Open( domain%bc(ii)%type ) ) then
            q = domain%bc(ii)%pw
            m = nint( domain%blk(b)%matID(Im,Jm,Km) )
            call Darcy_Cell_Coeffs( m, q, domain%blk(b)%TO(Im,Jm,Km), domain%blk(b)%chiO(:,Im,Jm,Km), &
                                    [b, Im, Jm, Km], eta_w, Gw, eps_w, rho_w, h_w )
            ! The gas crosses the face at the wall temperature its BC routine
            ! computed this stage (bcv%Tw_face; the cell's where no wall BC set
            ! one: a coupled face, 103), carried by the face mass flux of the pressure solve itself
            ! (Open_Face_Fluxes' expression): edot_pg = h_g(p_w, T_w) mdot_pg.
            ! An earlier version averaged h Gamma of the cell with
            ! h_g(p_w, T_cell) Gamma_w: the enthalpy at the cell temperature, an
            ! O(dx) flux error that made open faces first order (exact steady
            ! transpiration, test/pyrolysis/exact/transpiration).
            Tf = domain%blk(b)%T(Im,Jm,Km)
            if ( domain%bcv(domain%bc(ii)%val)%Tw_face > 0.0d0 ) Tf = domain%bcv(domain%bc(ii)%val)%Tw_face
            call Gas_State( m, q, Tf, W, h, mu, [b, Im, Jm, Km] )
            Gf = 0.5d0 * ( Tensor9( domain%blk(b)%gam_pg(:,Im,Jm,Km) ) + Gw )
            call Wall_Terms( domain%blk(b), Gf, Im, Jm, Km, Fm, .true., Cw, Ew, A )
            inflow = h * ( Cw * ( q - domain%blk(b)%p_pg(Im,Jm,Km) ) + s * Ew )
            domain%blk(b)%R(Im,Jm,Km) = domain%blk(b)%R(Im,Jm,Km) - inflow
            domain%bc(ii)%edot_pg = - inflow / A
          elseif ( domain%bc(ii)%type == 101 ) then
            ! the gas enthalpy flux of the connection: Connection_Terms on the
            ! two cells' h Gamma of this stage
            q = domain%bcpg(1,domain%bc(ii)%aux)
            call Connection_Terms( domain%blk(b), domain%bc(ii), domain%bcv(domain%bc(ii)%val), domain%bcpg(:,domain%bc(ii)%aux), &
                                   wk(b)%g(:,Im,Jm,Km), &
                                   wk(domain%bc(ii)%bs)%g(:,domain%bc(ii)%is,domain%bc(ii)%js,domain%bc(ii)%ks), &
                                   Cw, Ew, A )
            inflow = Cw * ( q - domain%blk(b)%p_pg(Im,Jm,Km) ) + s * Ew
            domain%blk(b)%R(Im,Jm,Km) = domain%blk(b)%R(Im,Jm,Km) - inflow
            domain%bcc(domain%bc(ii)%aux)%qh_if = inflow
          endif
        enddo
        !$omp end do
      enddo
    enddo

  end subroutine Darcy_Energy_Flux


  !> Convergence-residual contribution of the pressure: per block, the sum over
  !> cells of ((p - p^n)/p-ref)^2, added to that block's entry of res_block, so
  !> that a run whose temperature is stationary while p still moves (the
  !> quasi-steady Picard iterations of gates 4.2/4.3, a solid with cp -> infinity)
  !> does not stop as converged. Per block, like Pyrolysis_Residual (the
  !> same residual at any rank count). Outside the parallel region, like
  !> Compute_Residual.
  subroutine Darcy_Residual ( domain, res_block )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    real(R8), intent(inout) :: res_block(:)   ! (domain%nb)
    ! Local
    integer  :: b, i, j, k
    real(R8) :: res

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      res = 0.0d0
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        res = res + ( ( domain%blk(b)%p_pg(i,j,k) - domain%blk(b)%p_pgO(i,j,k) ) / obj_darcy%p_ref )**2
      enddo ; enddo ; enddo
      res_block(b) = res_block(b) + res
    enddo

  end subroutine Darcy_Residual



  ! ---------------------------------------------------------------------------
  !  The TR-BDF2 pressure step (time-scheme = tr-bdf2)
  ! ---------------------------------------------------------------------------

  !> The connected components of the graph whose nodes are the blocks and whose edges
  !> are the block connections (every 101 record; IO_BC reads a periodic face 201 as one), into cmp(b) = 1..ncmp,
  !> numbered from the lowest block of each. Not the correction groups of Setup_Groups: those join line-implicit
  !> blocks only, and only where their lines continue or lie side by side, so two blocks a 101 face joins can sit
  !> in different groups (or none); every group lies inside one component. Every rank builds the same map from the
  !> full bc list. Serial (Darcy_Setup_Blocks).
  subroutine Setup_Components ( domain )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    ! Local
    integer :: b, a, ii, head, tail
    integer :: queue(domain%nb)

    if ( allocated(cmp) ) deallocate( cmp )
    allocate( cmp(domain%nb) )
    cmp = 0 ; ncmp = 0
    do b = 1, domain%nb
      if ( cmp(b) /= 0 ) cycle
      ncmp = ncmp + 1
      cmp(b) = ncmp
      queue(1) = b ; head = 1 ; tail = 1
      do while ( head <= tail )
        a = queue(head) ; head = head + 1
        do ii = 1, domain%nbound
          if ( domain%bc(ii)%type /= 101 ) cycle
          if ( domain%bc(ii)%b == a .and. cmp(domain%bc(ii)%bs) == 0 ) then
            cmp(domain%bc(ii)%bs) = ncmp ; tail = tail + 1 ; queue(tail) = domain%bc(ii)%bs
          elseif ( domain%bc(ii)%bs == a .and. cmp(domain%bc(ii)%b) == 0 ) then
            cmp(domain%bc(ii)%b) = ncmp ; tail = tail + 1 ; queue(tail) = domain%bc(ii)%b
          endif
        enddo
      enddo
    enddo

  end subroutine Setup_Components


  !> The wall value of every open face of this rank's blocks at the three states of the
  !> step, qst(1:3) = q at t^n, t^n + gamma dt and t^(n+1). Serial, outside the parallel region, after
  !> Ablation_Update_Env (which set bc%pw to the value of t^(n+1)); once per step, before the doubled first step.
  subroutine Darcy_Stage_Wall_Pressures ( domain, t_n, dt )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_pyrolysis
    use FUSS_Mod_MPI, only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    real(R8), intent(in) :: t_n, dt
    ! Local
    integer  :: i, m
    real(R8) :: v(7), t1, tg, ta, tb, qg

    t1 = t_n + dt
    tg = t_n + TR_G * dt
    do i = 1, domain%nbound
      if ( .not. Darcy_Is_Open( domain%bc(i)%type ) ) cycle
      if ( .not. is_local_block( domain%bc(i)%b ) ) cycle
      select case ( domain%bc(i)%type )
        case (306)
          ! the env table at the three times (Ablation_Update_Env evaluated it at t^(n+1) into pw)
          v = domain%bca(domain%bc(i)%aux)%env%eval( t_n )
          domain%bctr(domain%bc(i)%tro)%qst(1) = v(1)
          v = domain%bca(domain%bc(i)%aux)%env%eval( tg )
          domain%bctr(domain%bc(i)%tro)%qst(2) = v(1)
          domain%bctr(domain%bc(i)%tro)%qst(3) = domain%bc(i)%pw
        case (307)
          ! the exchange values of the last two steps with their times (without the times the
          ! quadratic is first order): none -> the step-end value (one step), one -> the line, two -> the quadratic
          associate ( bc => domain%bc(i), tr => domain%bctr(domain%bc(i)%tro), ab => domain%bca(domain%bc(i)%aux) )
            ta = ab%twh(1) ; tb = ab%twh(2)
            tr%qst(1) = bc%pw ; qg = bc%pw
            if ( ab%nwh >= 1 ) then
              tr%qst(1) = ab%pwh(2)
              if ( t1 > tb ) qg = ab%pwh(2) + ( tg - tb ) / ( t1 - tb ) * ( bc%pw - ab%pwh(2) )
            endif
            if ( ab%nwh >= 2 .and. ta < tb .and. tb < t1 ) then
              ! difference form about pw (the weights sum to one): exact for equal exchange values
              qg = bc%pw + ( ab%pwh(1) - bc%pw ) * ( tg - tb ) * ( tg - t1 ) / ( ( ta - tb ) * ( ta - t1 ) ) &
                         + ( ab%pwh(2) - bc%pw ) * ( tg - ta ) * ( tg - t1 ) / ( ( tb - ta ) * ( tb - t1 ) )
            endif
            ! inside the gas table of the face cell's material (Gas_State reads the wall tensor's pressure)
            m  = nint( domain%blk(bc%b)%matID(bc%i,bc%j,bc%k) )
            tr%qst(2) = min( max( qg, obj_pyrolysis%mat(m)%p_lev(1) ), obj_pyrolysis%mat(m)%p_lev(obj_pyrolysis%mat(m)%Np) )
            tr%qst(3) = bc%pw
            ! the history of the next step: once per step (this routine runs once, before the doubled first step),
            ! and only when the clock moved (the times of the quadratic stay distinct)
            if ( ab%nwh == 0 .or. t1 > tb ) then
              ab%pwh(1) = ab%pwh(2) ; ab%twh(1) = ab%twh(2)
              ab%pwh(2) = bc%pw     ; ab%twh(2) = t1
              ab%nwh    = min( ab%nwh + 1, 2 )
            endif
          end associate
        case default
          domain%bctr(domain%bc(i)%tro)%qst(:) = domain%bc(i)%pw
      end select
    enddo

  end subroutine Darcy_Stage_Wall_Pressures


  !> The predicted state of cell (i,j,k) of blk at the fraction c of a step of size dt, extrapolated from the last two
  !> step ends with the step ratio r = dt/dt_prev (r = 1 while dt_prev <= 0): p^ = p^n + c r (p^n - p^(n-1)) (p^n
  !> where it falls below p^n/2 or leaves the gas table of the cell's material), T^ = T^n + c r (T^n - T^(n-1)), and
  !> T^(c/2) likewise for the rates (T^n where either falls below T^n/2 or leaves the T range of the material's solid
  !> and gas tables), chi^ = Advance_Reaction(chi^n, kappa(T^(c/2)), c dt), and dG = sum_r eps_rho_F_r (chi^_r -
  !> chi^n_r) [kg/m3], the gas the solid releases over c dt. Without r a jump of the step leaves an O(dt) error in
  !> eta_1 = eta(T^), the next step's stored coefficient: on darcy/heated0d_type2 with the step doubled by a restart,
  !> against the same deck at vnn/64, the pressure after the jump fell at orders 0.76, 0.63, 0.40 over four halvings
  !> of the step without r, and at 1.88, 2.29 (then at the reference's floor) with r here and in the production's T*
  !> (TR_Coeffs); the time-step ladders, whose steps are constant or move smoothly, moved by at most 0.2 %.
  subroutine TR_Predict ( blk, m, i, j, k, c, dt, ph, Th, chh, dG )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    use FUSS_Config_Types_m,   only: obj_pyrolysis
    use FUSS_Lib_Pyrolysis,    only: Reaction_Rate, Advance_Reaction
    use FUSS_Finite_m,         only: Not_Finite
    implicit none
    type(FUSS_block_type), intent(in) :: blk
    integer,  intent(in)  :: m, i, j, k
    real(R8), intent(in)  :: c, dt
    real(R8), intent(out) :: ph, Th, chh(:), dG
    ! Local
    integer  :: r
    real(R8) :: pn, Tn, Tm, kap, Tlo, Thi, cr

    cr  = c
    if ( blk%dt_prev(i,j,k) > 0.0d0 ) cr = c * ( dt / blk%dt_prev(i,j,k) )
    pn  = blk%p_pgO(i,j,k)
    Tn  = blk%TO(i,j,k)
    Tlo = real( max( obj_pyrolysis%mat(m)%Tlo_s, obj_pyrolysis%mat(m)%Tlo_g ), R8 )
    Thi = real( min( obj_pyrolysis%mat(m)%Thi_s, obj_pyrolysis%mat(m)%Thi_g ), R8 )
    ph  = pn + cr * ( pn - blk%p_prev(i,j,k) )
    ! a NaN or an infinity passes every comparison below as false: tested apart, by its bits (Not_Finite)
    if ( Not_Finite( ph ) ) ph = pn
    if ( ph < 0.5d0 * pn .or. ph < obj_pyrolysis%mat(m)%p_lev(1) .or. &
         ph > obj_pyrolysis%mat(m)%p_lev(obj_pyrolysis%mat(m)%Np) ) ph = pn
    Th  = Tn + cr * ( Tn - blk%T_prev(i,j,k) )
    if ( Not_Finite( Th ) ) Th = Tn
    if ( Th < 0.5d0 * Tn .or. Th < Tlo .or. Th >= Thi ) Th = Tn
    Tm  = Tn + 0.5d0 * cr * ( Tn - blk%T_prev(i,j,k) )
    if ( Not_Finite( Tm ) ) Tm = Tn
    if ( Tm < 0.5d0 * Tn .or. Tm < Tlo .or. Tm >= Thi ) Tm = Tn
    chh = blk%chiO(:,i,j,k)
    dG  = 0.0d0
    do r = obj_pyrolysis%mat_sub_offset(m-1) + 1, obj_pyrolysis%mat_sub_offset(m)
      kap    = Reaction_Rate( m, r, Tm )
      chh(r) = Advance_Reaction( blk%chiO(r,i,j,k), kap, obj_pyrolysis%reac(r)%m, c * dt )
      dG     = dG + obj_pyrolysis%reac(r)%eps_rho_F * ( chh(r) - blk%chiO(r,i,j,k) )
    enddo

  end subroutine TR_Predict


  !> The TR-BDF2 pressure step in the stored-gas form, in place of the backward-Euler
  !> body of Solve_Pressure when obj_darcy%trbdf2. Inside the parallel region. States 1 = (p^n, Gamma_0),
  !> 2 = stage gamma, 3 = stage 1 (= p^(n+1)); the open faces' wall values and tensors of the three states in
  !> bctr%qst(1:3), bctr%gw(:,1:3). The checks of every stage solve are kept per block (TR_Check) and reduced once
  !> per step (TR_Decide); the components of the 101 graph that fell back are re-solved by backward
  !> Euler from the start-of-step state (TR_Coeffs 4, Assemble_Stage mode 2 = Assemble's row), the others keep
  !> their TR-BDF2 pressure, unchanged bit for bit (identity rows, Assemble_Stage).
  subroutine Solve_Pressure_TR ( domain, t_end )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_ablation
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    real(R8), intent(in) :: t_end   ! t^(n+1), the time of the darcy.txt rows
    ! Local
    integer :: b, i, j, k, ip

    ! the checks of this step
    !$omp single
    fallb = 0.0d0 ; pminb = huge(1.0d0) ; pmaxb = -huge(1.0d0)
    nsw_g = 0 ; nsw_1 = 0 ; nsw_be = 0
    !$omp end single
    call Face_Sums_Zero ( domain, .false. )

    ! state 0: Gamma_0, eta^n and pi* (Solve_Pressure's step 1), the wall tensors at q_0; F_0 = F(p^n; Gamma_0)
    ! from one flux-only pass (p_pg = p^n: Copy_State)
    call TR_Coeffs ( domain, 1 )
    call TR_Gam_Halo ( domain )
    call Fill_Ghost_p( domain )
    call Assemble_Stage( domain, 1, 0, .false. )
    call TR_Copy_F0 ( domain )
    call Face_Sums_Accumulate ( domain, 1, TR_W, .false. )

    ! stage gamma: Gamma_gamma at the predicted state, eta_gamma (the quadratic), X_gamma = F_0 + S_gamma V/(d dt)
    call TR_Coeffs ( domain, 2 )
    call TR_Gam_Halo ( domain )
    call TR_Sweeps ( domain, 2, 1, .false., nsw_g )
    call TR_Check ( domain )
    do ip = 1, TR_NPICARD
      call TR_Picard ( domain, 2 )
      call TR_Gam_Halo ( domain )
      call TR_Sweeps ( domain, 2, 1, .false., nsw_g )
      call TR_Check ( domain )
    enddo
    call Face_Sums_Accumulate ( domain, 2, TR_W, .false. )

    ! stage 1: Gamma_1 at the predicted state, eta_1, X_1 = (w/d)(F_0 + F_gamma) + pi* V/d; F_gamma = flx of
    ! stage gamma's last pass, at its converged pressure
    call TR_Coeffs ( domain, 3 )
    call TR_Gam_Halo ( domain )
    call TR_Sweeps ( domain, 3, 1, .false., nsw_1 )
    call TR_Check ( domain )
    do ip = 1, TR_NPICARD
      call TR_Picard ( domain, 3 )
      call TR_Gam_Halo ( domain )
      call TR_Sweeps ( domain, 3, 1, .false., nsw_1 )
      call TR_Check ( domain )
    enddo
    call Face_Sums_Accumulate ( domain, 3, TR_D, .false. )
    call TR_Keep_Stage1 ( domain )

    ! the decision, once per step over every rank, per component; the components that fell back: backward Euler
    call TR_Decide ( domain )
    if ( any_fall ) then
      call TR_Coeffs ( domain, 4 )
      call TR_Gam_Halo ( domain )
      call TR_Sweeps ( domain, 3, 2, .true., nsw_be )
      call Face_Sums_Zero ( domain, .true. )
      call Face_Sums_Accumulate ( domain, 3, 1.0d0, .true. )   ! the backward-Euler state alone, weight 1
    endif

    ! derived fields of p^(n+1) (Solve_Pressure's step 4); the stored-gas coefficient of the step; the history
    call Darcy_Update_Velocity( domain )
    call Open_Face_Fluxes_TR( domain )
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      !$omp do collapse(3) schedule(static) private(i,j,k)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        if ( act(b) ) then
          domain%blk(b)%eta_st(i,j,k) = Eta_Star( domain%blk(b)%eta_pg(i,j,k), domain%blk(b)%eta_prev(i,j,k) )
        else
          domain%blk(b)%eta_st(i,j,k) = wk(b)%e1(i,j,k)
        endif
        domain%blk(b)%eta_prev(i,j,k) = domain%blk(b)%eta_pg(i,j,k)
        ! h' of the next step's eta_gamma quadratic: THIS step's size, taken after this step's use of the old
        ! one (in Darcy_Shift_History dtlocal already holds the next step's size: Compute_dt runs first)
        domain%blk(b)%dt_prev(i,j,k)  = domain%blk(b)%dtlocal(i,j,k)
      enddo ; enddo ; enddo
      !$omp end do
    enddo

    call TR_Log ( domain, t_end )

  end subroutine Solve_Pressure_TR


  !> Exchange_Gam_Halo after a coefficient pass (the neighbours' Gamma of the state across the ranks), as
  !> Solve_Pressure does once a step. Inside the parallel region.
  subroutine TR_Gam_Halo ( domain )
    use FUSS_Advanced_Types_m
#ifdef USE_MPI
    use FUSS_Mod_MPI, only: mpi_size_
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain

#ifdef USE_MPI
    if ( mpi_size_ > 1 ) then
      !$omp barrier
      !$omp master
      call Exchange_Gam_Halo ( domain )
      !$omp end master
      !$omp barrier
    endif
#endif

  end subroutine TR_Gam_Halo


  !> The coefficients of one state, cell by cell, then the wall tensors of the open faces.
  !>   ic = 1  state 0: Gamma_0, eta^n, pi* as Solve_Pressure's step 1 (the exact propagator), but T* with the step
  !>           ratio, T* = T^n + (r/2) (T^n - T^(n-1)), as in TR_Predict; walls at (q_0, T^n, chi^n)
  !>   ic = 2  stage gamma: Gamma at (p^, T^, chi^) of c = gamma; eta_1 (into e1) from the call at c = 1; eta_gamma
  !>           the quadratic through (t^(n-1), eta_st_prev), (t^n, eta_stO), (t^(n+1), eta_1) at t^n + gamma dt,
  !>           h' = dt_prev (the linear form (1 - gamma) eta_stO + gamma eta_1 when dt_prev <= 0, eta_st_prev <= 0,
  !>           or the quadratic outside [min/2, 2 max] of the three); X_gamma = F_0 + S_gamma V/(d dt), S_gamma =
  !>           dG(gamma) + pi-source gamma dt; walls at (q_gamma, T^, chi^)
  !>   ic = 3  stage 1: Gamma at the prediction of c = 1; eta_c = eta_1; X_1 = (w/d)(F_0 + F_gamma) + pi* V/d (S_1 =
  !>           pi* dt); walls at (q_1, T^, chi^)
  !>   ic = 4  the backward-Euler re-solve, blocks of a fallen component only (act): p_pg = p^n, Gamma_0, eta^n and
  !>           pi* of Solve_Pressure (T* without the step ratio: backward Euler's own row), eta_c = Eta_Star(eta^n, eta^(n-1)),
  !>           X = pi* V; the wall tensor of Assemble, at (p_w, T^n, chi^n), into slot 3 (q_1 = p_w)
  subroutine TR_Coeffs ( domain, ic )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy, obj_pyrolysis
    use FUSS_Lib_Pyrolysis,  only: Darcy_Cell_Coeffs, Reaction_Rate, Advance_Reaction
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer, intent(in) :: ic
    ! Local
    integer  :: b, i, j, k, m, r, ii, n, Im, Jm, Km, sl
    real(R8) :: eta, Gam(3,3), eps, rho_g, h, pi, dt, kap, Tstar, V, ph, Th, dG, e1c, eg, eq, lm1, l1, x, hp
    real(R8) :: elo, ehi, hr
    real(R8) :: chh( obj_pyrolysis%nsub )      ! (size 0 without reactions: legal)

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      if ( ic == 4 ) then
        if ( .not. act(b) ) cycle
      endif
      !$omp do collapse(3) schedule(static) &
      !$omp&   private(i,j,k,m,r,eta,Gam,eps,rho_g,h,pi,dt,kap,Tstar,V,ph,Th,dG,e1c,eg,eq,lm1,l1,x,hp,elo,ehi,chh,hr)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        m  = nint( domain%blk(b)%matID(i,j,k) )
        dt = domain%blk(b)%dtlocal(i,j,k)
        V  = domain%blk(b)%vol(i,j,k)
        select case ( ic )
          case (1, 4)
            pi = obj_darcy%pi_source
            hr = 1.0d0
            if ( ic == 1 .and. domain%blk(b)%dt_prev(i,j,k) > 0.0d0 ) hr = dt / domain%blk(b)%dt_prev(i,j,k)
            Tstar = domain%blk(b)%TO(i,j,k) + ( 0.5d0 * hr ) * ( domain%blk(b)%TO(i,j,k) - domain%blk(b)%T_prev(i,j,k) )
            do r = obj_pyrolysis%mat_sub_offset(m-1) + 1, obj_pyrolysis%mat_sub_offset(m)
              kap = Reaction_Rate( m, r, Tstar )
              pi  = pi + obj_pyrolysis%reac(r)%eps_rho_F * &
                    ( Advance_Reaction( domain%blk(b)%chiO(r,i,j,k), kap, obj_pyrolysis%reac(r)%m, dt ) &
                      - domain%blk(b)%chiO(r,i,j,k) ) / dt
            enddo
            call Darcy_Cell_Coeffs( m, domain%blk(b)%p_pgO(i,j,k), domain%blk(b)%TO(i,j,k), domain%blk(b)%chiO(:,i,j,k), &
                                    [b, i, j, k], eta, Gam, eps, rho_g, h )
            domain%blk(b)%eta_pg(i,j,k)   = eta
            domain%blk(b)%gam_pg(:,i,j,k) = Pack9( Gam )
            domain%blk(b)%pi_pg(i,j,k)    = pi
            if ( ic == 4 ) then
              domain%blk(b)%p_pg(i,j,k) = domain%blk(b)%p_pgO(i,j,k)
              wk(b)%etac(i,j,k) = Eta_Star( domain%blk(b)%eta_pg(i,j,k), domain%blk(b)%eta_prev(i,j,k) )
              wk(b)%xs(i,j,k)   = domain%blk(b)%pi_pg(i,j,k) * V
            endif
          case (2)
            call TR_Predict ( domain%blk(b), m, i, j, k, 1.0d0, dt, ph, Th, chh, dG )
            call Darcy_Cell_Coeffs( m, ph, Th, chh, [b, i, j, k], e1c, Gam, eps, rho_g, h )
            wk(b)%e1(i,j,k) = e1c
            call TR_Predict ( domain%blk(b), m, i, j, k, TR_G, dt, ph, Th, chh, dG )
            call Darcy_Cell_Coeffs( m, ph, Th, chh, [b, i, j, k], eta, Gam, eps, rho_g, h )
            domain%blk(b)%gam_pg(:,i,j,k) = Pack9( Gam )
            ! eta_gamma in difference form about eta_stO: equal coefficients give eta_stO exactly, by construction. No
            ! test pins it, none needs to: a steady pressure multiplies a zero storage difference, and every identity
            ! check compares runs that share the coefficient
            eg = domain%blk(b)%eta_stO(i,j,k) + TR_G * ( e1c - domain%blk(b)%eta_stO(i,j,k) )
            hp = domain%blk(b)%dt_prev(i,j,k)
            if ( hp > 0.0d0 .and. domain%blk(b)%eta_st_prev(i,j,k) > 0.0d0 ) then
              x   = TR_G * dt
              lm1 = x * ( x - dt ) / ( hp * ( hp + dt ) )
              l1  = x * ( x + hp ) / ( dt * ( dt + hp ) )
              eq  = domain%blk(b)%eta_stO(i,j,k) + lm1 * ( domain%blk(b)%eta_st_prev(i,j,k) - domain%blk(b)%eta_stO(i,j,k) ) &
                                                 + l1  * ( e1c - domain%blk(b)%eta_stO(i,j,k) )
              elo = 0.5d0 * min( domain%blk(b)%eta_st_prev(i,j,k), domain%blk(b)%eta_stO(i,j,k), e1c )
              ehi = 2.0d0 * max( domain%blk(b)%eta_st_prev(i,j,k), domain%blk(b)%eta_stO(i,j,k), e1c )
              if ( eq >= elo .and. eq <= ehi ) eg = eq
            endif
            wk(b)%etac(i,j,k) = eg
            wk(b)%xs(i,j,k)   = wk(b)%f0(i,j,k) + ( dG + obj_darcy%pi_source * TR_G * dt ) * V / ( TR_D * dt )
          case (3)
            call TR_Predict ( domain%blk(b), m, i, j, k, 1.0d0, dt, ph, Th, chh, dG )
            call Darcy_Cell_Coeffs( m, ph, Th, chh, [b, i, j, k], eta, Gam, eps, rho_g, h )
            domain%blk(b)%gam_pg(:,i,j,k) = Pack9( Gam )
            wk(b)%etac(i,j,k) = wk(b)%e1(i,j,k)
            wk(b)%xs(i,j,k)   = ( TR_W / TR_D ) * ( wk(b)%f0(i,j,k) + wk(b)%flx(i,j,k) ) &
                              + domain%blk(b)%pi_pg(i,j,k) * V / TR_D
        end select
      enddo ; enddo ; enddo
      !$omp end do
    enddo

    ! the wall tensors of the state on this rank's open faces, at the face cell's state of the stage
    sl = min( ic, 3 )
    !$omp do schedule(dynamic) private(ii,n,b,Im,Jm,Km,m,dt,ph,Th,chh,dG,eta,Gam,eps,rho_g,h)
    do ii = 1, domain%n_local_bc
      n = domain%local_bc_idx(ii)
      if ( .not. Darcy_Is_Open( domain%bc(n)%type ) ) cycle
      b = domain%bc(n)%b
      if ( .not. is_local_block(b) ) cycle
      if ( ic == 4 ) then
        if ( .not. act(b) ) cycle
      endif
      Im = domain%bc(n)%i ; Jm = domain%bc(n)%j ; Km = domain%bc(n)%k
      m  = nint( domain%blk(b)%matID(Im,Jm,Km) )
      dt = domain%blk(b)%dtlocal(Im,Jm,Km)
      select case ( ic )
        case (1)
          call Darcy_Cell_Coeffs( m, domain%bctr(domain%bc(n)%tro)%qst(1), domain%blk(b)%TO(Im,Jm,Km), &
                                  domain%blk(b)%chiO(:,Im,Jm,Km), [b, Im, Jm, Km], eta, Gam, eps, rho_g, h )
        case (4)
          call Darcy_Cell_Coeffs( m, domain%bc(n)%pw, domain%blk(b)%TO(Im,Jm,Km), domain%blk(b)%chiO(:,Im,Jm,Km), &
                                  [b, Im, Jm, Km], eta, Gam, eps, rho_g, h )
        case default
          call TR_Predict ( domain%blk(b), m, Im, Jm, Km, merge( TR_G, 1.0d0, ic == 2 ), dt, ph, Th, chh, dG )
          call Darcy_Cell_Coeffs( m, domain%bctr(domain%bc(n)%tro)%qst(ic), Th, chh, [b, Im, Jm, Km], eta, Gam, eps, rho_g, h )
      end select
      domain%bctr(domain%bc(n)%tro)%gw(:,sl) = Pack9( Gam )
    enddo
    !$omp end do

  end subroutine TR_Coeffs


  !> The Picard correction: Gamma of the cells at the stage pressure just solved -- clamped into the gas table
  !> of the cell's material: a pressure outside it is flagged already (TR_Check) and the step falls back, while
  !> Gas_State would stop the run -- with T^ and chi^ of the prediction; eta_c, X_c and the wall tensors stay.
  subroutine TR_Picard ( domain, ic )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_pyrolysis
    use FUSS_Lib_Pyrolysis,  only: Darcy_Cell_Coeffs
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer, intent(in) :: ic
    ! Local
    integer  :: b, i, j, k, m
    real(R8) :: eta, Gam(3,3), eps, rho_g, h, dt, ph, Th, dG, pc
    real(R8) :: chh( obj_pyrolysis%nsub )      ! (size 0 without reactions: legal)

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      !$omp do collapse(3) schedule(static) private(i,j,k,m,eta,Gam,eps,rho_g,h,dt,ph,Th,dG,pc,chh)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        m  = nint( domain%blk(b)%matID(i,j,k) )
        dt = domain%blk(b)%dtlocal(i,j,k)
        call TR_Predict ( domain%blk(b), m, i, j, k, merge( TR_G, 1.0d0, ic == 2 ), dt, ph, Th, chh, dG )
        pc = min( max( domain%blk(b)%p_pg(i,j,k), obj_pyrolysis%mat(m)%p_lev(1) ), &
                  obj_pyrolysis%mat(m)%p_lev(obj_pyrolysis%mat(m)%Np) )
        call Darcy_Cell_Coeffs( m, pc, Th, chh, [b, i, j, k], eta, Gam, eps, rho_g, h )
        domain%blk(b)%gam_pg(:,i,j,k) = Pack9( Gam )
      enddo ; enddo ; enddo
      !$omp end do
    enddo

  end subroutine TR_Picard


  !> F_0 = the net inflow of the flux-only pass (Assemble_Stage mode 0 leaves it in flx).
  subroutine TR_Copy_F0 ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer :: b, i, j, k

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      !$omp do collapse(3) schedule(static) private(i,j,k)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        wk(b)%f0(i,j,k) = wk(b)%flx(i,j,k)
      enddo ; enddo ; enddo
      !$omp end do
    enddo

  end subroutine TR_Copy_F0


  !> The checks of the stage solve just converged, per block, into fallb, pminb, pmaxb:
  !> a pressure outside [p_lev(1), p_lev(Np)] of the cell's material, or a stored gas eta_c p <= 0, flags the
  !> block with 1, a pressure that is not finite with 2, an eta_c that is not finite beside a finite pressure with 3
  !> (2 and 3: TR_Log's NOTICE; pminb, pmaxb take the finite pressures).
  !> This rank's blocks only, no MPI: TR_Decide reduces once per step.
  subroutine TR_Check ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy, obj_pyrolysis
    use FUSS_Mod_MPI,        only: is_local_block
    use FUSS_Finite_m,       only: Not_Finite
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    ! Local
    integer  :: b, i, j, k, m
    real(R8) :: p

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      !$omp single
      fall_blk = 0.0d0 ; pmin_blk = huge(1.0d0) ; pmax_blk = -huge(1.0d0)
      !$omp end single
      !$omp do collapse(3) schedule(static) private(i,j,k,m,p) reduction(max: fall_blk, pmax_blk) reduction(min: pmin_blk)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        m = nint( domain%blk(b)%matID(i,j,k) )
        p = domain%blk(b)%p_pg(i,j,k)
        ! a NaN or an infinity passes every comparison below as false: the pressure, then the stored-gas coefficient
        ! eta_c of a finite pressure, are tested first and apart, by their bits. No input reaches these tests (the
        ! history is refused at read, the predictions guarded): each is covered by a plant run once (a NaN set into
        ! one stage pressure, then into one eta_c), not by a permanent test
        if ( Not_Finite( p ) ) then
          fall_blk = max( fall_blk, 2.0d0 )
        else
          if ( Not_Finite( wk(b)%etac(i,j,k) ) ) then
            fall_blk = max( fall_blk, 3.0d0 )
          elseif ( p < obj_pyrolysis%mat(m)%p_lev(1) .or. p > obj_pyrolysis%mat(m)%p_lev(obj_pyrolysis%mat(m)%Np) .or. &
                   wk(b)%etac(i,j,k) * p <= 0.0d0 ) then
            fall_blk = max( fall_blk, 1.0d0 )
          endif
          pmin_blk = min( pmin_blk, p / obj_darcy%p_ref )
          pmax_blk = max( pmax_blk, p / obj_darcy%p_ref )
        endif
      enddo ; enddo ; enddo
      !$omp end do
      !$omp single
      fallb(b) = max( fallb(b), fall_blk )
      pminb(b) = min( pminb(b), pmin_blk )
      pmaxb(b) = max( pmaxb(b), pmax_blk )
      !$omp end single
    enddo

  end subroutine TR_Check


  !> The per-block residual (relative, as darcy.txt prints it) and the last change of stage 1's last
  !> solve, for the rows of the blocks that keep their TR-BDF2 pressure.
  subroutine TR_Keep_Stage1 ( domain )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    ! Local
    integer :: b

    !$omp single
    do b = 1, domain%nb
      if ( rref_max > 0.0d0 ) then
        resb1(b) = resb(b) / rref_max
      else
        resb1(b) = resb(b)
      endif
    enddo
    dp1 = dp_max
    !$omp end single

  end subroutine TR_Keep_Stage1


  !> The step's decision, ONE MAX over the ranks of every block's checks (the flags,
  !> the pressure extremes), then per component: act(b) = some block of b's component flagged a stage. Every rank
  !> and thread then takes the same path for every component (the flags are MAXes of 0/1 over the cells of the
  !> SAME iterates, whose values do not depend on the thread or rank count: the module header).
  subroutine TR_Decide ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: is_local_block
#ifdef USE_MPI
    use FUSS_Mod_MPI, only: mpi_size_, mpi_allreduce_max_r8_array
#endif
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    ! Local
    integer :: b, nb
    real(R8), allocatable :: fc(:)
#ifdef USE_MPI
    real(R8), allocatable :: ctl(:)
#endif

    nb = domain%nb
#ifdef USE_MPI
    if ( mpi_size_ > 1 ) then
      !$omp barrier
      !$omp master
      allocate( ctl(3*nb) )
      do b = 1, nb
        if ( is_local_block(b) ) then
          ctl(b) = fallb(b) ; ctl(nb+b) = -pminb(b) ; ctl(2*nb+b) = pmaxb(b)
        else
          ctl(b) = 0.0d0 ; ctl(nb+b) = -huge(1.0d0) ; ctl(2*nb+b) = -huge(1.0d0)
        endif
      enddo
      call mpi_allreduce_max_r8_array ( ctl, 3*nb )
      fallb = ctl(1:nb) ; pminb = -ctl(nb+1:2*nb) ; pmaxb = ctl(2*nb+1:3*nb)
      deallocate( ctl )
      !$omp end master
      !$omp barrier
    endif
#endif
    !$omp single
    allocate( fc(ncmp) )
    fc = 0.0d0
    do b = 1, nb
      fc(cmp(b)) = max( fc(cmp(b)), fallb(b) )        ! fallb holds every block here (the MAX above, or one rank)
    enddo
    do b = 1, nb
      act(b) = ( fc(cmp(b)) > 0.0d0 )
    enddo
    any_fall = any( act )
    deallocate( fc )
    !$omp end single

  end subroutine TR_Decide


  !> The darcy.txt rows of a tr-bdf2 step (root; not on the first pass of a new run's
  !> doubled first step, as Solve_Pressure): backward Euler's six columns first -- sweeps, resid, dp_last of the block's
  !> last solve (stage 1, or the backward-Euler re-solve of its component on a fallback step) -- then the
  !> stage-gamma sweeps, the Picard re-solves per stage, the block's component, its fallback (0/1) and the
  !> extremes of the block's checked stage pressures / p-ref (the rejected stages on a fallback step).
  subroutine TR_Log ( domain, t_end )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_io, obj_sim_param
    use FUSS_Global_m,       only: FUSS_phase_prefix
    use FUSS_Mod_MPI,        only: mpi_is_root
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    real(R8), intent(in) :: t_end
    ! Local
    integer  :: b, u, ios, nsw, ifl
    real(R8) :: res, dpl
    character(len=256) :: file
    character(len=64)  :: what

    !$omp single
    ! a stage pressure, or the eta_c of a finite one, that is not finite (TR_Check's 2, 3; the larger is named when a
    ! block has both; fallb holds every block here, as in TR_Decide)
    if ( mpi_is_root .and. .not. nan_noticed ) then
      do b = 1, domain%nb
        if ( fallb(b) >= 2.0d0 ) then
          what = 'a stage pressure'
          if ( fallb(b) >= 3.0d0 ) what = 'the stored-gas coefficient eta_c of a cell'
          write(*,'(A,I0,A,A,A,I0,A,I0,A)') ' [NOTICE] Darcy tr-bdf2, step ', domain%iter, ': ', trim(what), &
            ' of block ', b, ' is not finite (NaN or infinity); its set of blocks (comp ', cmp(b), &
            ') falls back to backward Euler (this notice once per run; darcy.txt pmin, pmax: the finite stage pressures)'
          nan_noticed = .true.
          exit
        endif
      enddo
    endif
    if ( mpi_is_root .and. .not. first_step_pending ) then
      file = 'OUTPUT/'//trim(FUSS_phase_prefix)//'darcy.txt'
      if ( .not. diag_started ) then
        if ( obj_sim_param%newrun ) then
          open( newunit=u, file=trim(file), status='replace', action='write', iostat=ios )
          if ( ios == 0 ) write(u,'(A)') '# iter  time  block  sweeps  resid  dp_last  sweeps_g  picard  comp  fallback'// &
            '  pmin  pmax   (time-scheme = tr-bdf2: sweeps, resid, dp_last of the block''s last solve, stage 1 or the '// &
            'backward-Euler re-solve of its component; sweeps_g of stage gamma; pmin, pmax the extremes of the checked '// &
            'stage pressures / p-ref)'
        else
          open( newunit=u, file=trim(file), status='unknown', position='append', action='write', iostat=ios )
        endif
        diag_started = .true.
      else
        open( newunit=u, file=trim(file), status='old', position='append', action='write', iostat=ios )
      endif
      if ( ios == 0 ) then
        do b = 1, domain%nb
          if ( act(b) ) then
            nsw = nsw_be ; dpl = dp_max ; ifl = 1
            if ( rref_max > 0.0d0 ) then
              res = resb(b) / rref_max
            else
              res = resb(b)
            endif
          else
            nsw = nsw_1 ; dpl = dp1 ; ifl = 0 ; res = resb1(b)
          endif
          write(u,'(I8,ES24.16,I6,I10,2ES16.8,I10,I4,I6,I3,2ES16.8)') domain%iter, t_end, b, nsw, res, dpl, nsw_g, &
            TR_NPICARD, cmp(b), ifl, pminb(b), pmaxb(b)
        enddo
        close(u)
      endif
      if ( mod( domain%iter, obj_io%shell_diter ) == 0 ) &
        write(*,'(A,I0,A,I0,A,I0)') '   [Darcy] tr-bdf2 sweeps ', nsw_g, ' + ', nsw_1, '  blocks fallen back ', count( act )
    endif
    !$omp end single

  end subroutine TR_Log


  !> Assemble for a state of the TR-BDF2 step (a copy with three substitutions): the step dt
  !> -> fac dt in the storage (fac = d in a stage, 1 in the backward-Euler re-solve), eta* -> eta_c (etac), pi V ->
  !> X_c (xs); the open face's wall value and tensor from qst(ic), gw(:,ic); flx = the net inflow of the pass.
  !> mode 0: fluxes only (F_0); 1: a TR-BDF2 stage; 2: the backward-Euler row of Assemble. masked: the blocks of
  !> components that did not fall back (.not. act) get identity rows (dgl = dga = 1, rhs = p, nothing else), so
  !> that Update leaves their pressure bit for bit (Thomas, Jacobi, the line and group corrections of zero rows).
  subroutine Assemble_Stage ( domain, ic, mode, masked )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy
    use FUSS_Lib_Pyrolysis,  only: Darcy_Cell_Coeffs
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer, intent(in) :: ic, mode
    logical, intent(in) :: masked
    ! Local
    integer  :: b, i, j, k, ni, nj, nk, bd, fc, lower, upper, ii, Im, Jm, Km, Fm, Dir
    real(R8) :: C, E, F, Cw, Ew, s, A, q, inflow, Gw(3,3), V, dt, ast, st, r_c, etas, fac, xc
    logical  :: skip

    fac = 1.0d0
    if ( mode == 1 ) fac = TR_D

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      ni = domain%blk(b)%dim(1) ; nj = domain%blk(b)%dim(2) ; nk = domain%blk(b)%dim(3)
      bd = obj_darcy%blk_dir(b)
      skip = masked
      if ( skip ) skip = .not. act(b)

      !$omp do collapse(3) schedule(static) private(i,j,k)
      do k = 1, nk ; do j = 1, nj ; do i = 1, ni
        wk(b)%res(i,j,k) = 0.0d0 ; wk(b)%dgl(i,j,k) = 0.0d0 ; wk(b)%dga(i,j,k) = 0.0d0
        wk(b)%rhs(i,j,k) = 0.0d0 ; wk(b)%lo(i,j,k)  = 0.0d0 ; wk(b)%hi(i,j,k)  = 0.0d0
        wk(b)%dgx(i,j,k) = 0.0d0 ; wk(b)%cx(:,i,j,k) = 0.0d0
        if ( skip ) then
          wk(b)%dgl(i,j,k) = 1.0d0 ; wk(b)%dga(i,j,k) = 1.0d0 ; wk(b)%rhs(i,j,k) = domain%blk(b)%p_pg(i,j,k)
          wk(b)%flx(i,j,k) = 0.0d0
        endif
      enddo ; enddo ; enddo
      !$omp end do
      if ( skip ) cycle

      ! interior faces: each thread owns whole lines of the face direction,
      ! so the two-cell scatter cannot race (Mod_Fluxes' collapse(2) pattern)
      !$omp do collapse(2) schedule(static) private(i,j,k,C,E,F) reduction(max: fmax)
      do k = 1, nk ; do j = 1, nj
        do i = 1, ni - 1
          call Face_Terms( domain%blk(b), domain%blk(b)%gam_pg, 1, i, j, k, C, E )
          F = C * ( domain%blk(b)%p_pg(i+1,j,k) - domain%blk(b)%p_pg(i,j,k) ) + E
          call Scatter( wk(b), bd, 1, i, j, k, i+1, j, k, C, E, F, &
                        domain%blk(b)%p_pg(i,j,k), domain%blk(b)%p_pg(i+1,j,k) )
          fmax = max( fmax, abs(F) )
        enddo
      enddo ; enddo
      !$omp end do

      !$omp do collapse(2) schedule(static) private(i,j,k,C,E,F) reduction(max: fmax)
      do k = 1, nk ; do i = 1, ni
        do j = 1, nj - 1
          call Face_Terms( domain%blk(b), domain%blk(b)%gam_pg, 2, i, j, k, C, E )
          F = C * ( domain%blk(b)%p_pg(i,j+1,k) - domain%blk(b)%p_pg(i,j,k) ) + E
          call Scatter( wk(b), bd, 2, i, j, k, i, j+1, k, C, E, F, &
                        domain%blk(b)%p_pg(i,j,k), domain%blk(b)%p_pg(i,j+1,k) )
          fmax = max( fmax, abs(F) )
        enddo
      enddo ; enddo
      !$omp end do

      !$omp do collapse(2) schedule(static) private(i,j,k,C,E,F) reduction(max: fmax)
      do j = 1, nj ; do i = 1, ni
        do k = 1, nk - 1
          call Face_Terms( domain%blk(b), domain%blk(b)%gam_pg, 3, i, j, k, C, E )
          F = C * ( domain%blk(b)%p_pg(i,j,k+1) - domain%blk(b)%p_pg(i,j,k) ) + E
          call Scatter( wk(b), bd, 3, i, j, k, i, j, k+1, C, E, F, &
                        domain%blk(b)%p_pg(i,j,k), domain%blk(b)%p_pg(i,j,k+1) )
          fmax = max( fmax, abs(F) )
        enddo
      enddo ; enddo
      !$omp end do
    enddo

    ! boundary faces, block by block and face by face as BC_Fluxes does: a
    ! corner cell has entries on several faces, never twice on one
    upper = 0
    do b = 1, domain%nb
      do fc = 1, 6
        lower = upper + 1
        upper = upper + domain%n_bf(b,fc)
        if ( .not. is_local_block(b) ) cycle
        bd = obj_darcy%blk_dir(b)
        skip = masked
        if ( skip ) skip = .not. act(b)
        !$omp do schedule(dynamic) private(ii,Im,Jm,Km,Fm,Dir,Cw,Ew,s,A,q,inflow,Gw) reduction(max: fmax)
        do ii = lower, upper
          if ( skip ) then
            if ( domain%bc(ii)%type == 101 ) ccon(c101(ii)) = 0.0d0   ! no group-correction coupling from an identity row
            cycle
          endif
          Im = domain%bc(ii)%i ; Jm = domain%bc(ii)%j ; Km = domain%bc(ii)%k ; Fm = domain%bc(ii)%f
          Dir = ( Fm + 1 ) / 2
          s = real( 1 - 2 * mod(Fm,2), R8 )
          if ( Darcy_Is_Open( domain%bc(ii)%type ) ) then
            q  = domain%bctr(domain%bc(ii)%tro)%qst(ic)
            Gw = Tensor9( domain%bctr(domain%bc(ii)%tro)%gw(:,ic) )
            call Wall_Terms( domain%blk(b), 0.5d0 * ( Tensor9( domain%blk(b)%gam_pg(:,Im,Jm,Km) ) + Gw ), &
                             Im, Jm, Km, Fm, .true., Cw, Ew, A )
          elseif ( domain%bc(ii)%type == 101 ) then
            ! block-Jacobi connection: the ghost
            ! value of the previous sweep and the interior face kernel on both
            ! blocks' data -- face metric (M + Mg)/2, face tensor from the two
            ! cells' own lagged coefficients, both tangential stencils -- so
            ! the two sides evaluate one flux and the gas mass is conserved
            q = domain%bcpg(1,domain%bc(ii)%aux)
            call Connection_Terms( domain%blk(b), domain%bc(ii), domain%bcv(domain%bc(ii)%val), domain%bcpg(:,domain%bc(ii)%aux), &
                                   domain%blk(b)%gam_pg(:,Im,Jm,Km), &
                                   domain%blk(domain%bc(ii)%bs)%gam_pg(:,domain%bc(ii)%is,domain%bc(ii)%js, &
                                   domain%bc(ii)%ks), Cw, Ew, A )
            ccon(c101(ii)) = Cw
          else
            cycle
          endif
          inflow = Cw * ( q - domain%blk(b)%p_pg(Im,Jm,Km) ) + s * Ew
          wk(b)%res(Im,Jm,Km) = wk(b)%res(Im,Jm,Km) + inflow
          wk(b)%dga(Im,Jm,Km) = wk(b)%dga(Im,Jm,Km) + Cw
          ! the face's conductance on the line diagonal whatever its direction
          ! (a face across the lines too, as Scatter's; the value beyond it
          ! from the previous sweep): line Jacobi with the full diagonal
          wk(b)%dgl(Im,Jm,Km) = wk(b)%dgl(Im,Jm,Km) + Cw
          wk(b)%rhs(Im,Jm,Km) = wk(b)%rhs(Im,Jm,Km) + Cw * q + s * Ew
          fmax = max( fmax, abs(inflow) )
        enddo
        !$omp end do
      enddo
    enddo

    ! cells: source and storage, the residual, the diagonals
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      skip = masked
      if ( skip ) skip = .not. act(b)
      !$omp single
      resid_blk = 0.0d0
      if ( skip ) resb(b) = 0.0d0
      !$omp end single
      if ( skip ) cycle
      !$omp do collapse(3) schedule(static) private(i,j,k,V,dt,ast,st,r_c,etas,xc) &
      !$omp&   reduction(max: resid_max, resid_blk, smax, floor_max)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        V  = domain%blk(b)%vol(i,j,k)
        dt = fac * domain%blk(b)%dtlocal(i,j,k)
        wk(b)%flx(i,j,k) = wk(b)%res(i,j,k)
        xc = 0.0d0
        if ( mode == 0 ) then
          ast = 0.0d0 ; st = 0.0d0
        else
          xc = wk(b)%xs(i,j,k)
          ! Storage of the stored gas mass G (as in Assemble):
          ! G^(n+1) - G^n with G^n = eta_stO p^n the mass the previous solve left
          ! stored and G^(n+1) = eta* p the mass this one stores, eta* = 2 eta^n -
          ! eta^(n-1) the end-of-step coefficient extrapolated from the two
          ! lagged equation-of-state values (eta^n on the first step). The sum
          ! over steps telescopes, so the gas mass is conserved exactly, and E
          ! carries this same G (FUSS_Lib_Pyrolysis, type-2 section), so no gas
          ! mass is ever priced at the absolute h_g; G departs from the equation
          ! of state only by the O(dt^2) error of the extrapolation, re-anchored
          ! every step. Written as eta* (p - p^n) + (eta* - eta_stO) p^n: on a
          ! stationary sealed field both parts are exactly zero, so the residual
          ! is exactly zero as the stop test demands when no flux and no source
          ! exist; the literal eta* p - G^n is not (the compiler contracts it into
          ! a fused multiply-add and the rounding error of one product survives,
          ! seen: 1.4e-21 kg/s on sealed_nosource). The reference magnitude counts
          ! both terms whole.
          etas = wk(b)%etac(i,j,k)
          ast  = etas * ( V / dt )
          st   = ( etas * ( domain%blk(b)%p_pg(i,j,k) - domain%blk(b)%p_pgO(i,j,k) ) &
                 + ( etas - domain%blk(b)%eta_stO(i,j,k) ) * domain%blk(b)%p_pgO(i,j,k) ) * ( V / dt )
          wk(b)%rhs(i,j,k) = wk(b)%rhs(i,j,k) + domain%blk(b)%eta_stO(i,j,k) * domain%blk(b)%p_pgO(i,j,k) * ( V / dt )
          smax = max( smax, abs( etas * domain%blk(b)%p_pg(i,j,k) * ( V / dt ) ), &
                            abs( domain%blk(b)%eta_stO(i,j,k) * domain%blk(b)%p_pgO(i,j,k) * ( V / dt ) ) )
        endif
        r_c = wk(b)%res(i,j,k) + xc - st
        wk(b)%res(i,j,k) = r_c
        wk(b)%dgl(i,j,k) = wk(b)%dgl(i,j,k) + ast
        wk(b)%dga(i,j,k) = wk(b)%dga(i,j,k) + ast
        wk(b)%rhs(i,j,k) = wk(b)%rhs(i,j,k) + xc
        resid_max = max( resid_max, abs(r_c) )
        resid_blk = max( resid_blk, abs(r_c) )
        smax = max( smax, abs( xc ) )
        floor_max = max( floor_max, 64.0d0 * epsilon(1.0d0) * wk(b)%dga(i,j,k) * abs( domain%blk(b)%p_pg(i,j,k) ) )
      enddo ; enddo ; enddo
      !$omp end do
      !$omp single
      resb(b) = resid_blk
      !$omp end single
    enddo

  end subroutine Assemble_Stage


  !> One stage solve -- Solve_Pressure's steps 2 and 3 (the sweeps, their control and diagnostics over the
  !> ranks, the failure stop), a copy with Assemble_Stage( domain, ic, mode, masked ) in place of Assemble; nsw
  !> gains the sweeps of the solve.
  subroutine TR_Sweeps ( domain, ic, mode, masked, nsw )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy
    use FUSS_Mod_MPI,        only: is_local_block
#ifdef USE_MPI
    use FUSS_Mod_MPI,        only: mpi_size_, mpi_allreduce_max_r8_array
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer, intent(in)    :: ic, mode
    logical, intent(in)    :: masked
    integer, intent(inout) :: nsw
    ! Local
    integer  :: b, i, j, k, bw, iw, jw, kw
    real(R8) :: rw
#ifdef USE_MPI
    real(R8) :: ctl(4)
#endif

    ! 2. sweeps: residual of the current iterate (ghosts refreshed first),
    !    stop test, update into p_new, copy. nsweep counts applied updates;
    !    at least one is applied per step, so a line-implicit block solves
    !    its lagged system exactly every step (one sweep on a 1-D line) and
    !    the stop test judges the UPDATED iterate.
    !$omp single
    nsweep = 0 ; done = .false. ; dp_max = 0.0d0
    !$omp end single
    do
      call Fill_Ghost_p( domain )
      !$omp single
      resid_max = 0.0d0 ; fmax = 0.0d0 ; smax = 0.0d0 ; floor_max = 0.0d0
      !$omp end single
      call Assemble_Stage( domain, ic, mode, masked )
#ifdef USE_MPI
      ! the sweep control over every rank: one decision, so every
      ! rank sweeps the same count -- one that stopped early would leave the
      ! others waiting in the next halo
      if ( mpi_size_ > 1 ) then
        !$omp barrier
        !$omp master
        ctl = [ resid_max, fmax, smax, floor_max ]
        call mpi_allreduce_max_r8_array ( ctl, 4 )
        resid_max = ctl(1) ; fmax = ctl(2) ; smax = ctl(3) ; floor_max = ctl(4)
        !$omp end master
        !$omp barrier
      endif
#endif
      !$omp single
      rref_max = max( fmax, smax )
      ! The residual cannot be evaluated below the round-off of its largest
      ! terms: each face flux C (p_R - p_L) carries an error of order
      ! epsilon C p, so a converged line solve on a nearly uniform field at
      ! a large permeability (adiabatic0d_type2/heated0d_type2: K = 1e-7 m2, fluxes vanishing as
      ! the source dies) shows |r| ~ epsilon sum_f C_f |p| whatever the sweep
      ! count. floor_max is that bound (64 epsilon times the largest
      ! diagonal-times-pressure term: 16 left the 0-D case at the cap).
      done = ( nsweep >= 1 .and. ( resid_max <= obj_darcy%tol * rref_max .or. resid_max <= floor_max ) ) &
             .or. ( nsweep >= obj_darcy%max_iter )
      !$omp end single
      if ( done ) exit
      call Update( domain )
      !$omp single
      nsweep = nsweep + 1
      !$omp end single
    enddo

#ifdef USE_MPI
    ! the diagnostics of every block for root's darcy.txt: each block's largest
    ! residual from its own rank, the largest change of the step over the ranks
    if ( mpi_size_ > 1 ) then
      !$omp barrier
      !$omp master
      do b = 1, domain%nb
        if ( .not. is_local_block(b) ) resb(b) = 0.0d0
      enddo
      call mpi_allreduce_max_r8_array ( resb, domain%nb )
      ctl(1) = dp_max
      call mpi_allreduce_max_r8_array ( ctl(1:1), 1 )
      dp_max = ctl(1)
      !$omp end master
      !$omp barrier
    endif
#endif

    ! 3. failure, diagnostics (one thread; the arrays are shared)
    !$omp single
    if ( resid_max > obj_darcy%tol * rref_max .and. resid_max > floor_max ) then
      rw = -1.0d0 ; bw = 0 ; iw = 0 ; jw = 0 ; kw = 0
      do b = 1, domain%nb
        if ( .not. is_local_block(b) ) cycle
        do k = 1, domain%blk(b)%dim(3) ; do j = 1, domain%blk(b)%dim(2) ; do i = 1, domain%blk(b)%dim(1)
          if ( abs( wk(b)%res(i,j,k) ) > rw ) then
            rw = abs( wk(b)%res(i,j,k) ) ; bw = b ; iw = i ; jw = j ; kw = k
          endif
        enddo ; enddo ; enddo
      enddo
      write(*,'(A,I0,A)') ' [ERROR] Darcy (tr-bdf2): the pressure sweeps of state ', ic, ' did not converge within max-iter'
      write(*,'(A,I0,A,ES12.4,A,ES12.4)') '         sweeps ', nsweep, ', max |r|/R_ref = ', rw / max( rref_max, tiny(1.0d0) ), &
        ', tol = ', obj_darcy%tol
      write(*,'(A,ES12.4,A,ES12.4,A,ES12.4,A)') '         max |r| = ', rw, ' kg/s, R_ref = ', rref_max, &
        ' kg/s, round-off floor = ', floor_max, ' kg/s'
      write(*,'(A,4I6)') '         worst cell b, i, j, k =', bw, iw, jw, kw
#ifdef USE_MPI
      call fuss_abort_in_thread ( 1 )   ! with MPI; the line below is then not reached
#endif
      error stop 1
    endif
    nsw = nsw + nsweep
    !$omp end single

  end subroutine TR_Sweeps


  !> Face_Terms with the face tensor Gf given (a one-sided half, Gamma_L/2 or Gamma_R/2: Darcy_Face
  !> is linear in it), the same stencil.
  subroutine Face_Terms_G ( blk, Gf, d, i, j, k, C, E )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    use FUSS_Lib_Diffusive_Tensor, only: Darcy_Face
    implicit none
    type(FUSS_block_type), intent(in) :: blk
    real(R8), intent(in)  :: Gf(3,3)
    integer,  intent(in)  :: d, i, j, k
    real(R8), intent(out) :: C, E

    select case ( d )
      case (1)
        ! (Gf given)
        call Darcy_Face( Gf, blk%dir(1)%f(i,j,k)%n, blk%dir(1)%f(i,j,k)%A, &
                         blk%p_pg(i,j-1,k), blk%p_pg(i,j+1,k), blk%p_pg(i+1,j-1,k), blk%p_pg(i+1,j+1,k), &
                         blk%p_pg(i,j,k-1), blk%p_pg(i,j,k+1), blk%p_pg(i+1,j,k-1), blk%p_pg(i+1,j,k+1), &
                         blk%M(i,j,k)%c, blk%M(i+1,j,k)%c, 1, 2, 3, C, E )
      case (2)
        ! (Gf given)
        call Darcy_Face( Gf, blk%dir(2)%f(i,j,k)%n, blk%dir(2)%f(i,j,k)%A, &
                         blk%p_pg(i-1,j,k), blk%p_pg(i+1,j,k), blk%p_pg(i-1,j+1,k), blk%p_pg(i+1,j+1,k), &
                         blk%p_pg(i,j,k-1), blk%p_pg(i,j,k+1), blk%p_pg(i,j+1,k-1), blk%p_pg(i,j+1,k+1), &
                         blk%M(i,j,k)%c, blk%M(i,j+1,k)%c, 2, 1, 3, C, E )
      case default
        ! (Gf given)
        call Darcy_Face( Gf, blk%dir(3)%f(i,j,k)%n, blk%dir(3)%f(i,j,k)%A, &
                         blk%p_pg(i-1,j,k), blk%p_pg(i+1,j,k), blk%p_pg(i-1,j,k+1), blk%p_pg(i+1,j,k+1), &
                         blk%p_pg(i,j-1,k), blk%p_pg(i,j+1,k), blk%p_pg(i,j-1,k+1), blk%p_pg(i,j+1,k+1), &
                         blk%M(i,j,k)%c, blk%M(i,j,k+1)%c, 3, 1, 2, C, E )
    end select

  end subroutine Face_Terms_G


  !> Zero the step's b-weighted face sums of this rank's blocks -- af of the interior
  !> faces, bctr%mbar of the open faces, bcaif of the connections; masked: of the blocks of the components that fell
  !> back only (their sums restart with the backward-Euler re-solve). Inside the parallel region.
  subroutine Face_Sums_Zero ( domain, masked )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    logical, intent(in) :: masked
    ! Local
    integer :: b, i, j, k, ii, n
    logical :: skip

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      skip = masked
      if ( skip ) skip = .not. act(b)
      if ( skip ) cycle
      !$omp do collapse(3) schedule(static) private(i,j,k)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        wk(b)%af(:,i,j,k) = 0.0d0
      enddo ; enddo ; enddo
      !$omp end do
    enddo
    !$omp do schedule(static) private(ii,n,b,skip)
    do ii = 1, domain%n_local_bc
      n = domain%local_bc_idx(ii)
      b = domain%bc(n)%b
      if ( .not. is_local_block(b) ) cycle
      skip = masked
      if ( skip ) skip = .not. act(b)
      if ( skip ) cycle
      if ( Darcy_Is_Open( domain%bc(n)%type ) ) domain%bctr(domain%bc(n)%tro)%mbar = 0.0d0
      if ( domain%bc(n)%type == 101 ) domain%bcaif(:,domain%bc(n)%aux) = 0.0d0
    enddo
    !$omp end do

  end subroutine Face_Sums_Zero


  !> Add bwt times the face flows of state ic (the current p_pg, its ghosts, gam_pg and the
  !> open faces' qst(ic), gw(:,ic)) to the step's face sums. An interior face's flow is split into its two one-sided
  !> halves, a_L = F(Gamma_L/2) and a_R = F(Gamma_R/2) (Darcy_Face is linear in the face tensor: a_L + a_R is the
  !> face flow of Assemble_Stage to round-off), so that Darcy_Energy_Flux_TR prices each half at its own cell's
  !> enthalpy, as Darcy_Energy_Flux's face tensor (h_L Gamma_L + h_R Gamma_R)/2 does; a connection likewise (aif:
  !> this cell's half, the neighbour's); an open face its whole inflow (mbar). Weights w, w, d for the states 0,
  !> gamma, 1 of a TR-BDF2 step (their sum is 1: mbar dt is the gas the step moves through the face); 1 for the
  !> backward-Euler state alone. Inside the parallel region; each cell writes only its own +d faces.
  subroutine Face_Sums_Accumulate ( domain, ic, bwt, masked )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer,  intent(in) :: ic
    real(R8), intent(in) :: bwt
    logical,  intent(in) :: masked
    ! Local
    integer  :: b, i, j, k, ni, nj, nk, ii, n, Im, Jm, Km, Fm
    real(R8) :: C, E, Cw, Ew, A, s, q, aL, aR, Gw(3,3)
    real(R8), parameter :: zero9(9) = 0.0d0
    logical  :: skip

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      skip = masked
      if ( skip ) skip = .not. act(b)
      if ( skip ) cycle
      ni = domain%blk(b)%dim(1) ; nj = domain%blk(b)%dim(2) ; nk = domain%blk(b)%dim(3)
      !$omp do collapse(3) schedule(static) private(i,j,k,C,E,aL,aR)
      do k = 1, nk ; do j = 1, nj ; do i = 1, ni
        if ( i < ni ) then
          call Face_Terms_G( domain%blk(b), 0.5d0 * Tensor9( domain%blk(b)%gam_pg(:,i,j,k) ), 1, i, j, k, C, E )
          aL = C * ( domain%blk(b)%p_pg(i+1,j,k) - domain%blk(b)%p_pg(i,j,k) ) + E
          call Face_Terms_G( domain%blk(b), 0.5d0 * Tensor9( domain%blk(b)%gam_pg(:,i+1,j,k) ), 1, i, j, k, C, E )
          aR = C * ( domain%blk(b)%p_pg(i+1,j,k) - domain%blk(b)%p_pg(i,j,k) ) + E
          wk(b)%af(1,i,j,k) = wk(b)%af(1,i,j,k) + bwt * aL
          wk(b)%af(2,i,j,k) = wk(b)%af(2,i,j,k) + bwt * aR
        endif
        if ( j < nj ) then
          call Face_Terms_G( domain%blk(b), 0.5d0 * Tensor9( domain%blk(b)%gam_pg(:,i,j,k) ), 2, i, j, k, C, E )
          aL = C * ( domain%blk(b)%p_pg(i,j+1,k) - domain%blk(b)%p_pg(i,j,k) ) + E
          call Face_Terms_G( domain%blk(b), 0.5d0 * Tensor9( domain%blk(b)%gam_pg(:,i,j+1,k) ), 2, i, j, k, C, E )
          aR = C * ( domain%blk(b)%p_pg(i,j+1,k) - domain%blk(b)%p_pg(i,j,k) ) + E
          wk(b)%af(3,i,j,k) = wk(b)%af(3,i,j,k) + bwt * aL
          wk(b)%af(4,i,j,k) = wk(b)%af(4,i,j,k) + bwt * aR
        endif
        if ( k < nk ) then
          call Face_Terms_G( domain%blk(b), 0.5d0 * Tensor9( domain%blk(b)%gam_pg(:,i,j,k) ), 3, i, j, k, C, E )
          aL = C * ( domain%blk(b)%p_pg(i,j,k+1) - domain%blk(b)%p_pg(i,j,k) ) + E
          call Face_Terms_G( domain%blk(b), 0.5d0 * Tensor9( domain%blk(b)%gam_pg(:,i,j,k+1) ), 3, i, j, k, C, E )
          aR = C * ( domain%blk(b)%p_pg(i,j,k+1) - domain%blk(b)%p_pg(i,j,k) ) + E
          wk(b)%af(5,i,j,k) = wk(b)%af(5,i,j,k) + bwt * aL
          wk(b)%af(6,i,j,k) = wk(b)%af(6,i,j,k) + bwt * aR
        endif
      enddo ; enddo ; enddo
      !$omp end do
    enddo

    !$omp do schedule(dynamic) private(ii,n,b,Im,Jm,Km,Fm,s,q,Gw,Cw,Ew,A,aL,aR,skip)
    do ii = 1, domain%n_local_bc
      n = domain%local_bc_idx(ii)
      b = domain%bc(n)%b
      if ( .not. is_local_block(b) ) cycle
      skip = masked
      if ( skip ) skip = .not. act(b)
      if ( skip ) cycle
      Im = domain%bc(n)%i ; Jm = domain%bc(n)%j ; Km = domain%bc(n)%k ; Fm = domain%bc(n)%f
      s = real( 1 - 2 * mod(Fm,2), R8 )
      if ( Darcy_Is_Open( domain%bc(n)%type ) ) then
        q  = domain%bctr(domain%bc(n)%tro)%qst(ic)
        Gw = Tensor9( domain%bctr(domain%bc(n)%tro)%gw(:,ic) )
        call Wall_Terms( domain%blk(b), 0.5d0 * ( Tensor9( domain%blk(b)%gam_pg(:,Im,Jm,Km) ) + Gw ), &
                         Im, Jm, Km, Fm, .true., Cw, Ew, A )
        domain%bctr(domain%bc(n)%tro)%mbar = domain%bctr(domain%bc(n)%tro)%mbar &
                                           + bwt * ( Cw * ( q - domain%blk(b)%p_pg(Im,Jm,Km) ) + s * Ew )
      elseif ( domain%bc(n)%type == 101 ) then
        q = domain%bcpg(1,domain%bc(n)%aux)
        call Connection_Terms( domain%blk(b), domain%bc(n), domain%bcv(domain%bc(n)%val), domain%bcpg(:,domain%bc(n)%aux), &
                               domain%blk(b)%gam_pg(:,Im,Jm,Km), zero9, Cw, Ew, A )
        aL = Cw * ( q - domain%blk(b)%p_pg(Im,Jm,Km) ) + s * Ew
        call Connection_Terms( domain%blk(b), domain%bc(n), domain%bcv(domain%bc(n)%val), domain%bcpg(:,domain%bc(n)%aux), &
                               zero9, &
                               domain%blk(domain%bc(n)%bs)%gam_pg(:,domain%bc(n)%is,domain%bc(n)%js,domain%bc(n)%ks), &
                               Cw, Ew, A )
        aR = Cw * ( q - domain%blk(b)%p_pg(Im,Jm,Km) ) + s * Ew
        domain%bcaif(1,domain%bc(n)%aux) = domain%bcaif(1,domain%bc(n)%aux) + bwt * aL
        domain%bcaif(2,domain%bc(n)%aux) = domain%bcaif(2,domain%bc(n)%aux) + bwt * aR
      endif
    enddo
    !$omp end do

  end subroutine Face_Sums_Accumulate


  !> Open_Face_Fluxes of a TR-BDF2 step: the mass flux leaving every open face is the step's
  !> b-weighted inflow, bc%mdot_pg = - mbar / A (mbar dt the gas the step moved through the face: the energy budget's
  !> M_gas_out then closes the stored-gas balance of the TR-BDF2 step); with dump-interface-flux the connections'
  !> qm_if = aif(1) + aif(2) likewise (Connection_Mass_Fluxes' quantity of the step).
  subroutine Open_Face_Fluxes_TR ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_ablation
    use FUSS_Lib_BC_Fluxes,  only: Face_Index
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: ii, n, b, Dir, Fi, Fj, Fk, Im, Jm, Km

    !$omp do schedule(dynamic) private(ii,n,b,Dir,Fi,Fj,Fk,Im,Jm,Km)
    do ii = 1, domain%n_local_bc
      n = domain%local_bc_idx(ii)
      b = domain%bc(n)%b
      if ( .not. is_local_block(b) ) cycle
      if ( Darcy_Is_Open( domain%bc(n)%type ) ) then
        Im = domain%bc(n)%i ; Jm = domain%bc(n)%j ; Km = domain%bc(n)%k
        call Face_Index( domain%bc(n)%f, Dir, Im, Jm, Km, Fi, Fj, Fk )
        domain%bc(n)%mdot_pg = - domain%bctr(domain%bc(n)%tro)%mbar / domain%blk(b)%dir(Dir)%f(Fi,Fj,Fk)%A
      elseif ( domain%bc(n)%type == 101 .and. obj_ablation%dump_interface_flux ) then
        domain%bcc(domain%bc(n)%aux)%qm_if = domain%bcaif(1,domain%bc(n)%aux) + domain%bcaif(2,domain%bc(n)%aux)
      endif
    enddo
    !$omp end do

  end subroutine Open_Face_Fluxes_TR


  !> Darcy_Energy_Flux of a TR-BDF2 step, a copy with the face flux h_L a_L + h_R a_R
  !> of the b-weighted one-sided face sums (Face_Sums_Accumulate), h = h_g at the stage's own pressure p_s = p^n +
  !> c_in (p^(n+1) - p^n) (c_in the time fraction of the stage's input state) and T_s, carried in slot 1 of wk%g
  !> (Exchange_G_Halo moves it); an open face h_g(q_s, T_w) times its b-weighted inflow; a 101 record h_loc a_loc +
  !> h_nb a_nb. The copied description of Darcy_Energy_Flux follows.
  !> The gas-enthalpy flux of the energy equation under type 2 (as
  !> PATO's fvc::laplacian(GammaHg, p)): + div(h_g Gamma grad p) added to
  !> blk%R with the convention of Diffusive_Flux (Res1 -= Flux, Res2 += Flux),
  !> the face tensor (g_L + g_R)/2 with g = h_g(p^(n+1), T_stage) Gamma^n; on
  !> an open face h_g(p_w, T_wall) times the pressure solve's face mass flux
  !> (T_wall from the face's BC routine, bcv%Tw_face). Called by Pyrolysis_Stage in place of the type-1 line
  !> integral, after BC_Fluxes, inside the parallel region. bc%edot_pg records
  !> the enthalpy flux leaving each open face for the energy budget.
  subroutine Darcy_Energy_Flux_TR ( domain, i_rk )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_time_scheme
    use FUSS_Lib_RK,        only: RK_stage
    use FUSS_Lib_BC_Fluxes, only: Face_Index
    use FUSS_Lib_Pyrolysis, only: Gas_State
    use FUSS_Mod_MPI,       only: is_local_block
#ifdef USE_MPI
    use FUSS_Mod_MPI,       only: mpi_size_
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer, intent(in) :: i_rk
    ! Local
    integer  :: b, i, j, k, ni, nj, nk, fc, lower, upper, ii, Im, Jm, Km, Fm, m, st, Dir, Fi, Fj, Fk
    real(R8) :: F, s, A, q, inflow, W, h, mu, Tf, cin, ccur, ps

    ! the time fraction of the stage's input state (Lib_Newstate's c_prev): SSP RK3 0, 1, 1/2; Heun 0, 1
    cin = 0.0d0 ; ccur = 0.0d0
    do st = 1, i_rk
      cin  = ccur
      ccur = RK_stage( st, obj_time_scheme%n_RK, ccur, 0.0d0, 1.0d0 )
    enddo

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      ni = domain%blk(b)%dim(1) ; nj = domain%blk(b)%dim(2) ; nk = domain%blk(b)%dim(3)

      !$omp do collapse(3) schedule(static) private(i,j,k,m,W,h,mu,ps)
      do k = 1, nk ; do j = 1, nj ; do i = 1, ni
        m = nint( domain%blk(b)%matID(i,j,k) )
        ps = domain%blk(b)%p_pgO(i,j,k) + cin * ( domain%blk(b)%p_pg(i,j,k) - domain%blk(b)%p_pgO(i,j,k) )
        call Gas_State( m, ps, domain%blk(b)%T(i,j,k), W, h, mu, [b, i, j, k] )
        wk(b)%g(:,i,j,k) = 0.0d0
        wk(b)%g(1,i,j,k) = h
      enddo ; enddo ; enddo
      !$omp end do

      !$omp do collapse(2) schedule(static) private(i,j,k,F)
      do k = 1, nk ; do j = 1, nj
        do i = 1, ni - 1
          F = wk(b)%g(1,i,j,k) * wk(b)%af(1,i,j,k) + wk(b)%g(1,i+1,j,k) * wk(b)%af(2,i,j,k)
          domain%blk(b)%R(i,j,k)   = domain%blk(b)%R(i,j,k)   - F
          domain%blk(b)%R(i+1,j,k) = domain%blk(b)%R(i+1,j,k) + F
        enddo
      enddo ; enddo
      !$omp end do

      !$omp do collapse(2) schedule(static) private(i,j,k,F)
      do k = 1, nk ; do i = 1, ni
        do j = 1, nj - 1
          F = wk(b)%g(1,i,j,k) * wk(b)%af(3,i,j,k) + wk(b)%g(1,i,j+1,k) * wk(b)%af(4,i,j,k)
          domain%blk(b)%R(i,j,k)   = domain%blk(b)%R(i,j,k)   - F
          domain%blk(b)%R(i,j+1,k) = domain%blk(b)%R(i,j+1,k) + F
        enddo
      enddo ; enddo
      !$omp end do

      !$omp do collapse(2) schedule(static) private(i,j,k,F)
      do j = 1, nj ; do i = 1, ni
        do k = 1, nk - 1
          F = wk(b)%g(1,i,j,k) * wk(b)%af(5,i,j,k) + wk(b)%g(1,i,j,k+1) * wk(b)%af(6,i,j,k)
          domain%blk(b)%R(i,j,k)   = domain%blk(b)%R(i,j,k)   - F
          domain%blk(b)%R(i,j,k+1) = domain%blk(b)%R(i,j,k+1) + F
        enddo
      enddo ; enddo
      !$omp end do
    enddo

#ifdef USE_MPI
    ! the neighbours' h_g Gamma of this stage across the ranks,
    ! for the connection rows below
    if ( mpi_size_ > 1 ) then
      !$omp barrier
      !$omp master
      call Exchange_G_Halo ( domain )
      !$omp end master
      !$omp barrier
    endif
#endif

    upper = 0
    do b = 1, domain%nb
      do fc = 1, 6
        lower = upper + 1
        upper = upper + domain%n_bf(b,fc)
        if ( .not. is_local_block(b) ) cycle
        !$omp do schedule(dynamic) private(ii,Im,Jm,Km,Fm,m,s,A,q,inflow,W,h,mu,Tf,Dir,Fi,Fj,Fk)
        do ii = lower, upper
          Im = domain%bc(ii)%i ; Jm = domain%bc(ii)%j ; Km = domain%bc(ii)%k ; Fm = domain%bc(ii)%f
          s = real( 1 - 2 * mod(Fm,2), R8 )
          if ( Darcy_Is_Open( domain%bc(ii)%type ) ) then
            ! q_s
            q = domain%bctr(domain%bc(ii)%tro)%qst(1) &
              + cin * ( domain%bctr(domain%bc(ii)%tro)%qst(3) - domain%bctr(domain%bc(ii)%tro)%qst(1) )
            m = nint( domain%blk(b)%matID(Im,Jm,Km) )
            ! The gas crosses the face at the wall temperature its BC routine
            ! computed this stage (bcv%Tw_face; the cell's where no wall BC set
            ! one: a coupled face, 103), carried by the face mass flux of the pressure solve itself
            ! (Open_Face_Fluxes' expression): edot_pg = h_g(p_w, T_w) mdot_pg.
            ! Not the mean of the cell's h Gamma and h_g(p_w, T_cell) Gamma_w: the
            ! enthalpy at the cell temperature is an O(dx) flux error that makes
            ! open faces first order (exact steady transpiration,
            ! test/pyrolysis/exact/transpiration).
            Tf = domain%blk(b)%T(Im,Jm,Km)
            if ( domain%bcv(domain%bc(ii)%val)%Tw_face > 0.0d0 ) Tf = domain%bcv(domain%bc(ii)%val)%Tw_face
            call Gas_State( m, q, Tf, W, h, mu, [b, Im, Jm, Km] )
            call Face_Index( Fm, Dir, Im, Jm, Km, Fi, Fj, Fk )
            A = domain%blk(b)%dir(Dir)%f(Fi,Fj,Fk)%A
            inflow = h * domain%bctr(domain%bc(ii)%tro)%mbar
            domain%blk(b)%R(Im,Jm,Km) = domain%blk(b)%R(Im,Jm,Km) - inflow
            domain%bc(ii)%edot_pg = - inflow / A
          elseif ( domain%bc(ii)%type == 101 ) then
            ! the gas enthalpy flux of the connection: Connection_Terms on the
            ! two cells' h Gamma of this stage
            inflow = wk(b)%g(1,Im,Jm,Km) * domain%bcaif(1,domain%bc(ii)%aux) &
                   + wk(domain%bc(ii)%bs)%g(1,domain%bc(ii)%is,domain%bc(ii)%js,domain%bc(ii)%ks) &
                     * domain%bcaif(2,domain%bc(ii)%aux)
            domain%blk(b)%R(Im,Jm,Km) = domain%blk(b)%R(Im,Jm,Km) - inflow
            domain%bcc(domain%bc(ii)%aux)%qh_if = inflow
          endif
        enddo
        !$omp end do
      enddo
    enddo

  end subroutine Darcy_Energy_Flux_TR

end module FUSS_Mod_Darcy
