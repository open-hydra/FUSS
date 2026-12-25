!> Pyrolysis stage work, energy budget and field-list glue.
!>
!> Pyrolysis_Stage runs once per Runge-Kutta stage between BC_Fluxes and the
!> user hook, inside the parallel region Explicit_Step opens (so every loop is
!> `!$omp do`, never `!$omp parallel do`), and does four things in order:
!>   (a) the exact closed-form kinetics increment of every reaction from the
!>       start-of-step chi at the stage temperature (blk%dchi),
!>   (b) the type-1 line integral of the gas production along the outflow
!>       direction (blk%mdot_pg), serial along each line and parallel across
!>       lines, so the result does not depend on the thread count,
!>   (c) the gas-advection flux added to blk%R, which telescopes over the
!>       interior faces of a line: the gas crosses an interior face at the
!>       mean temperature of its two cells and leaves through the outflow face
!>       at that face's wall temperature (bcv%Tw_face). An earlier version took
!>       the upstream cell's temperature at every face (donor cell): first order,
!>       ATC1's 100-cell mesh 7 K too hot at (1 mm, 1 s); now 1.9 K (type 2's
!>       interior faces were central already). Central differencing of the
!>       advection holds while the cell Peclet number mdot c_pg dx / k stays below
!>       2 (TACOT on mm cells: ~0.1),
!>   (d) the energy-budget sums, single-threaded in a fixed order, folded into
!>       the (a, a_n) accumulators with the scheme's own RK_stage weights, so
!>       the discrete balances of the energy-audit gate are identities of the update.
!> (d) must read blk%R AFTER (c) and BEFORE RK_Newstate (Compute_Cons_NoIRS
!> overwrites R in place with the scaled residual).
module FUSS_Mod_Pyrolysis
  use FUSS_Mod_MPI, only: fuss_abort
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none
  private
  public :: Pyrolysis_Assign_Setup, Pyrolysis_Init_Cells, Pyrolysis_Stage, Write_Energy_Budget, Pyrolysis_Residual
  public :: Pyrolysis_Budget_Rewind, Pyrolysis_Budget_Keep, Pyrolysis_Budget_Restore
  public :: Convert_T_To, Convert_T_From, Convert_Chi_To, Convert_Chi_From   ! the pyrolysis remap

  ! Energy-budget accumulators: Q_out = int sum_cells R dt (net
  ! outgoing flux, conduction + BC + gas advection), Q_gas_out = int sum_lines
  ! Mdot_n h_pg(T_n) dt, M_gas_out = int sum_lines Mdot_n dt, Q_src = int sum
  ! qvol V dt. Each is a pair (a, a_n): a_n = a saved at stage 1, then
  ! a = RK_stage(irk, n_RK, a, a_n, stage increment). They start at 0 on a
  ! restart as well (the budget file is appended; its Q columns count from
  ! the restart time). Kept per block: bud(:, b) holds block
  ! b's Q_out, Q_gas_out, M_gas_out, Q_src and bud_n(:, b) their stage-1
  ! values; the file's totals add the blocks in block order, which no rank
  ! count changes (Write_Energy_Budget).
  real(R8), allocatable, save :: bud(:,:), bud_n(:,:)
  logical,  save :: budget_file_started = .false.
  ! The bc entry of every line's outflow face (0 = none), by the line's two
  ! transverse indices and the block; built at the first stage (the BC file is
  ! read after Pyrolysis_Init_Cells).
  integer, allocatable, save :: exit_bc(:,:,:)
  ! The budget of an open stage that a coupler evaluates more than once (Mod_Explicit Stage_Keep / Stage_Restore):
  ! bud and bud_n as they were before its first evaluation, and whether they existed then
  real(R8), allocatable, save :: bud_keep(:,:), bud_n_keep(:,:)
  logical,  save :: bud_kept = .false.

contains

  !> Derived settings and the field-list converters. Called from Assign_Setup
  !> after Field_List_Init, when the feature is on.
  subroutine Pyrolysis_Assign_Setup ()
    use FUSS_Config_Types_m, only: obj_pyrolysis, obj_darcy
    use FUSS_Field_List_m,   only: Field_List_Set_Converters
    implicit none

    select case ( trim(obj_pyrolysis%outflow_direction) )
      case ('+i') ; obj_pyrolysis%out_dir = 1 ; obj_pyrolysis%out_sign =  1
      case ('-i') ; obj_pyrolysis%out_dir = 1 ; obj_pyrolysis%out_sign = -1
      case ('+j') ; obj_pyrolysis%out_dir = 2 ; obj_pyrolysis%out_sign =  1
      case ('-j') ; obj_pyrolysis%out_dir = 2 ; obj_pyrolysis%out_sign = -1
      case ('+k') ; obj_pyrolysis%out_dir = 3 ; obj_pyrolysis%out_sign =  1
      case ('-k') ; obj_pyrolysis%out_dir = 3 ; obj_pyrolysis%out_sign = -1
      case default; obj_pyrolysis%out_dir = 0 ; obj_pyrolysis%out_sign =  0   ! refused by Check_Pyrolysis_Compatibility
    end select

    obj_pyrolysis%description = 'type-1 gas closure, outflow '//trim(obj_pyrolysis%outflow_direction)
    if ( obj_darcy%enabled ) obj_pyrolysis%description = 'type-2 gas closure (Darcy pressure equation, [FUSS-Darcy])'

    call Field_List_Set_Converters( 'T',   Convert_T_To,   Convert_T_From )
    call Field_List_Set_Converters( 'chi', Convert_Chi_To, Convert_Chi_From )

  end subroutine Pyrolysis_Assign_Setup


  !> Caches of every cell from (T, chi) and the field-list round-trip self-check. Called from
  !> Setup_Cell_State once T, matID and chi are in place and Check_State has accepted them.
  subroutine Pyrolysis_Init_Cells ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_pyrolysis
    use FUSS_Lib_Pyrolysis,  only: Solid_State
    use FUSS_Mod_MPI,        only: is_local_block, mpi_is_root, mpi_allreduce_max_r8
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: b, i, j, k, m
    real(R8) :: tau, eps_pg, T0, dT, dchi, max_dT, max_dchi, red
    real(R8), allocatable :: chi0(:), q(:)

    max_dT = 0.0d0 ; max_dchi = 0.0d0
    allocate( chi0( obj_pyrolysis%nsub ), q( max(obj_pyrolysis%nsub, 1) ) )

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        ! a material of the tables with T inside its Newton bracket: Check_State refused every other cell before
        m = nint( domain%blk(b)%matID(i,j,k) )
        call Solid_State( m, domain%blk(b)%T(i,j,k), domain%blk(b)%chi(:,i,j,k), &
                          domain%blk(b)%rho_s(i,j,k), domain%blk(b)%cp_s(i,j,k), domain%blk(b)%k_s(i,j,k), tau, eps_pg )

        ! Round trip through the conserved quantities: chi first (T's
        ! converter reads the cell's chi), then T; both must come back.
        T0   = domain%blk(b)%T(i,j,k)
        chi0 = domain%blk(b)%chi(:,i,j,k)
        call Convert_Chi_To  ( domain%blk(b), i, j, k, q )
        call Convert_Chi_From( domain%blk(b), i, j, k, q )
        call Convert_T_To    ( domain%blk(b), i, j, k, q(1:1) )
        call Convert_T_From  ( domain%blk(b), i, j, k, q(1:1) )
        dT   = abs( domain%blk(b)%T(i,j,k) - T0 )
        dchi = maxval( abs( domain%blk(b)%chi(:,i,j,k) - chi0 ) )
        max_dT = max( max_dT, dT ) ; max_dchi = max( max_dchi, dchi )
        if ( dT > 1.0d-9 .or. dchi > 1.0d-14 ) then
          write(*,'(A)') ' [ERROR] pyrolysis: field-list round trip does not reproduce the state'
          write(*,'(A,4I6,A,ES12.4,A,ES12.4)') '         b, i, j, k =', b, i, j, k, '  |dT| = ', dT, '  |dchi| = ', dchi
          call fuss_abort ( 1 )
        endif
        domain%blk(b)%T(i,j,k)     = T0
        domain%blk(b)%chi(:,i,j,k) = chi0
      enddo ; enddo ; enddo
    enddo

    ! the largest over the ranks (each rank checks its own blocks), so the line does not depend on the number of ranks
    call mpi_allreduce_max_r8 ( max_dT, red )
    max_dT = red
    call mpi_allreduce_max_r8 ( max_dchi, red )
    max_dchi = red
    if ( mpi_is_root ) write(*,'(A,ES10.2,A,ES10.2)') '   Field list round-trip OK, max dT = ', max_dT, ' K, max dchi = ', max_dchi

  end subroutine Pyrolysis_Init_Cells


  ! --- field-list converters: conserved quantity per unit volume --

  !> T -> E(T, chi) (reads the cell's chi: remap chi before T). Type 2:
  !> the cell's pressure and stored gas mass G = eta_st p_pg enter E.
  subroutine Convert_T_To ( blk, i, j, k, q )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    use FUSS_Config_Types_m,   only: obj_pyrolysis, obj_darcy
    use FUSS_Lib_Pyrolysis,    only: Energy_Of, Energy_Of2
    implicit none
    type(FUSS_block_type), intent(inout) :: blk
    integer,  intent(in)    :: i, j, k
    real(R8), intent(inout) :: q(:)
    if ( obj_darcy%enabled ) then
      q(1) = Energy_Of2( nint(blk%matID(i,j,k)), blk%T(i,j,k), blk%chi(:,i,j,k), blk%p_pg(i,j,k), &
                         blk%eta_st(i,j,k) * blk%p_pg(i,j,k) )
      return
    endif
    q(1) = Energy_Of( nint(blk%matID(i,j,k)), blk%T(i,j,k), blk%chi(:,i,j,k), obj_pyrolysis%p_gas )
  end subroutine Convert_T_To

  subroutine Convert_T_From ( blk, i, j, k, q )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    use FUSS_Config_Types_m,   only: obj_pyrolysis, obj_darcy
    use FUSS_Lib_Pyrolysis,    only: Temperature_Of, Temperature_Of2
    implicit none
    type(FUSS_block_type), intent(inout) :: blk
    integer,  intent(in)    :: i, j, k
    real(R8), intent(inout) :: q(:)
    real(R8) :: T
    if ( obj_darcy%enabled ) then
      call Temperature_Of2( nint(blk%matID(i,j,k)), q(1), blk%chi(:,i,j,k), blk%p_pg(i,j,k), &
                            blk%eta_st(i,j,k) * blk%p_pg(i,j,k), blk%T(i,j,k), T, 0, i, j, k )
      blk%T(i,j,k) = T
      return
    endif
    call Temperature_Of( nint(blk%matID(i,j,k)), q(1), blk%chi(:,i,j,k), obj_pyrolysis%p_gas, blk%T(i,j,k), T, 0, i, j, k )
    blk%T(i,j,k) = T
  end subroutine Convert_T_From

  !> chi -> remaining sub-phase mass eps_i0 rho_i0 F_r (1 - chi_r); entries of
  !> other materials are 0.
  subroutine Convert_Chi_To ( blk, i, j, k, q )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    use FUSS_Config_Types_m,   only: obj_pyrolysis
    implicit none
    type(FUSS_block_type), intent(inout) :: blk
    integer,  intent(in)    :: i, j, k
    real(R8), intent(inout) :: q(:)
    integer :: m, r
    m = nint( blk%matID(i,j,k) )
    q = 0.0d0
    do r = obj_pyrolysis%mat_sub_offset(m-1) + 1, obj_pyrolysis%mat_sub_offset(m)
      q(r) = obj_pyrolysis%reac(r)%eps_rho_F * ( 1.0d0 - blk%chi(r,i,j,k) )
    enddo
  end subroutine Convert_Chi_To

  subroutine Convert_Chi_From ( blk, i, j, k, q )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    use FUSS_Config_Types_m,   only: obj_pyrolysis
    implicit none
    type(FUSS_block_type), intent(inout) :: blk
    integer,  intent(in)    :: i, j, k
    real(R8), intent(inout) :: q(:)
    integer :: m, r
    m = nint( blk%matID(i,j,k) )
    do r = obj_pyrolysis%mat_sub_offset(m-1) + 1, obj_pyrolysis%mat_sub_offset(m)
      if ( obj_pyrolysis%reac(r)%eps_rho_F > 0.0d0 ) &
        blk%chi(r,i,j,k) = min( max( 1.0d0 - q(r) / obj_pyrolysis%reac(r)%eps_rho_F, 0.0d0 ), 1.0d0 )
    enddo
  end subroutine Convert_Chi_From


  !> Area of the face of direction d at face index (i,j,k): face l of
  !> direction d sits between cells l and l+1 along d (Mod_Allocate_Data).
  pure function Face_Area ( blk, d, i, j, k ) result ( A )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    implicit none
    type(FUSS_block_type), intent(in) :: blk
    integer, intent(in) :: d, i, j, k
    real(R8) :: A
    A = blk%dir(d)%f(i,j,k)%A
  end function Face_Area


  !> The per-stage work (a)-(d) described in the module header.
  subroutine Pyrolysis_Stage ( domain, i_rk )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_pyrolysis, obj_time_scheme, obj_darcy
    use FUSS_Lib_Pyrolysis,  only: Reaction_Rate, Advance_Reaction, Gas_State
    use FUSS_Lib_RK,         only: RK_stage
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer, intent(in) :: i_rk
    ! Local
    integer  :: b, i, j, k, r, m, d, sg, t1, t2, nd, n1, n2, s, c, b1, b2, ic(3), id(3), n_rk
    real(R8) :: dt, kap, T, pi_tot, Mdot, Mdot_new, h_prev, W, h_pg, mu, A, p_gas
    real(R8) :: sumR, sumS, sumQg, sumMg, Tf

    ! Type 2: its own routine, so that this one stays the type-1 text
    if ( obj_darcy%enabled ) then
      call Pyrolysis_Stage2( domain, i_rk )
      return
    endif

    !$omp single
    if ( .not. allocated(exit_bc) ) call Build_Exit_Map ( domain )
    !$omp end single

    n_rk  = obj_time_scheme%n_RK
    p_gas = obj_pyrolysis%p_gas
    d  = obj_pyrolysis%out_dir
    sg = obj_pyrolysis%out_sign
    t1 = mod( d, 3 ) + 1
    t2 = mod( d + 1, 3 ) + 1

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle

      ! (a) kinetics: full-step increment from the start-of-step chi at the
      !     stage temperature; reactions of other materials keep dchi = 0.
      !$omp do collapse(3) schedule(static) private(i,j,k,m,r,dt,T,kap)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        m  = nint( domain%blk(b)%matID(i,j,k) )
        dt = domain%blk(b)%dtlocal(i,j,k)
        T  = domain%blk(b)%T(i,j,k)
        do r = obj_pyrolysis%mat_sub_offset(m-1) + 1, obj_pyrolysis%mat_sub_offset(m)
          kap = Reaction_Rate( m, r, T )
          domain%blk(b)%dchi(r,i,j,k) = Advance_Reaction( domain%blk(b)%chiO(r,i,j,k), kap, obj_pyrolysis%reac(r)%m, dt ) &
                                      - domain%blk(b)%chiO(r,i,j,k)
        enddo
      enddo ; enddo ; enddo
      !$omp end do

      ! (b)+(c) running integral along every line of the outflow direction, cells numbered from the sealed end;
      !     mdot_pg = Mdot / A(downstream face); advection flux into R, central: an interior face at the mean
      !     temperature of its two cells, the outflow face at its wall temperature. pi_tot is the realised stage
      !     production (increment over dt), so the energy-audit gate closes to round-off.
      nd = domain%blk(b)%dim(d)
      n1 = domain%blk(b)%dim(t1)
      n2 = domain%blk(b)%dim(t2)
      !$omp do collapse(2) schedule(static) private(b1,b2,s,c,ic,id,i,j,k,m,dt,pi_tot,r,Mdot,Mdot_new,h_prev,W,h_pg,mu,A,Tf)
      do b2 = 1, n2
      do b1 = 1, n1
        Mdot   = 0.0d0
        h_prev = 0.0d0
        do s = 1, nd
          if ( sg > 0 ) then
            c = s
          else
            c = nd + 1 - s
          endif
          ic(d) = c ; ic(t1) = b1 ; ic(t2) = b2
          i = ic(1) ; j = ic(2) ; k = ic(3)
          m  = nint( domain%blk(b)%matID(i,j,k) )
          dt = domain%blk(b)%dtlocal(i,j,k)
          pi_tot = 0.0d0
          do r = obj_pyrolysis%mat_sub_offset(m-1) + 1, obj_pyrolysis%mat_sub_offset(m)
            pi_tot = pi_tot + obj_pyrolysis%reac(r)%eps_rho_F * domain%blk(b)%dchi(r,i,j,k)
          enddo
          pi_tot   = pi_tot / dt
          Mdot_new = Mdot + pi_tot * domain%blk(b)%vol(i,j,k)
          ! the face the gas leaves this cell by: an interior face at the mean of
          ! its two cells' temperatures, the outflow face at its wall temperature
          if ( s < nd ) then
            id = ic ; id(d) = c + sg
            Tf = 0.5d0 * ( domain%blk(b)%T(i,j,k) + domain%blk(b)%T(id(1),id(2),id(3)) )
          else
            Tf = Exit_Temperature( domain, b, b1, b2, i, j, k )
          endif
          call Gas_State( m, p_gas, Tf, W, h_pg, mu, [b, i, j, k] )
          id = ic
          if ( sg < 0 ) id(d) = c - 1
          A = Face_Area( domain%blk(b), d, id(1), id(2), id(3) )
          domain%blk(b)%mdot_pg(i,j,k) = Mdot_new / A
          domain%blk(b)%R(i,j,k) = domain%blk(b)%R(i,j,k) + Mdot_new * h_pg - Mdot * h_prev
          Mdot   = Mdot_new
          h_prev = h_pg
        enddo
      enddo ; enddo
      !$omp end do
    enddo

    ! (d) budget sums: one thread, fixed order (k, j, i; lines in the same
    !     order), read from R after the advection flux was added and before
    !     RK_Newstate rescales R in place; folded per block (Budget_Fold).
    !$omp single
    if ( .not. allocated(bud) ) call Budget_Allocate ( domain%nb )
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      sumR = 0.0d0 ; sumS = 0.0d0 ; sumQg = 0.0d0 ; sumMg = 0.0d0
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        dt   = domain%blk(b)%dtlocal(i,j,k)
        sumR = sumR + domain%blk(b)%R(i,j,k) * dt
        sumS = sumS + domain%blk(b)%qvol(i,j,k) * domain%blk(b)%vol(i,j,k) * dt
      enddo ; enddo ; enddo
      nd = domain%blk(b)%dim(d)
      n1 = domain%blk(b)%dim(t1)
      n2 = domain%blk(b)%dim(t2)
      do b2 = 1, n2
      do b1 = 1, n1
        if ( sg > 0 ) then
          c = nd
        else
          c = 1
        endif
        ic(d) = c ; ic(t1) = b1 ; ic(t2) = b2
        i = ic(1) ; j = ic(2) ; k = ic(3)
        id = ic
        if ( sg < 0 ) id(d) = c - 1
        A  = Face_Area( domain%blk(b), d, id(1), id(2), id(3) )
        m  = nint( domain%blk(b)%matID(i,j,k) )
        dt = domain%blk(b)%dtlocal(i,j,k)
        Tf = Exit_Temperature( domain, b, b1, b2, i, j, k )
        call Gas_State( m, p_gas, Tf, W, h_pg, mu, [b, i, j, k] )
        Mdot  = domain%blk(b)%mdot_pg(i,j,k) * A
        sumQg = sumQg + Mdot * h_pg * dt
        sumMg = sumMg + Mdot * dt
      enddo ; enddo
      call Budget_Fold ( b, i_rk, n_rk, sumR, sumQg, sumMg, sumS )
    enddo
    !$omp end single

  end subroutine Pyrolysis_Stage


  !> The per-block accumulators, zero (a new run and a restart alike).
  subroutine Budget_Allocate ( nb )
    implicit none
    integer, intent(in) :: nb
    allocate( bud(4, nb), bud_n(4, nb) )
    bud = 0.0d0 ; bud_n = 0.0d0
  end subroutine Budget_Allocate


  !> One block's stage sums into its accumulators, with the scheme's RK_stage
  !> weights (the stage-1 values saved first): Q_out, Q_gas_out, M_gas_out, Q_src.
  subroutine Budget_Fold ( b, i_rk, n_rk, sumR, sumQg, sumMg, sumS )
    use FUSS_Lib_RK, only: RK_stage
    implicit none
    integer,  intent(in) :: b, i_rk, n_rk
    real(R8), intent(in) :: sumR, sumQg, sumMg, sumS
    if ( i_rk == 1 ) bud_n(:,b) = bud(:,b)
    bud(1,b) = RK_stage( i_rk, n_rk, bud(1,b), bud_n(1,b), sumR  )
    bud(2,b) = RK_stage( i_rk, n_rk, bud(2,b), bud_n(2,b), sumQg )
    bud(3,b) = RK_stage( i_rk, n_rk, bud(3,b), bud_n(3,b), sumMg )
    bud(4,b) = RK_stage( i_rk, n_rk, bud(4,b), bud_n(4,b), sumS  )
  end subroutine Budget_Fold


  !> exit_bc: the bc entry of the outflow face of every line (single-block type 1,
  !> guard 9; the map is sized for every block all the same).
  subroutine Build_Exit_Map ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_pyrolysis
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    ! Local
    integer :: ii, b, d, t1, t2, fout, n1, n2, ic(3)

    d  = obj_pyrolysis%out_dir
    t1 = mod( d, 3 ) + 1
    t2 = mod( d + 1, 3 ) + 1
    fout = merge( 2*d, 2*d - 1, obj_pyrolysis%out_sign > 0 )
    n1 = 1 ; n2 = 1
    do b = 1, domain%nb
      n1 = max( n1, domain%blk(b)%dim(t1) ) ; n2 = max( n2, domain%blk(b)%dim(t2) )
    enddo
    allocate( exit_bc(n1, n2, domain%nb) )
    exit_bc = 0
    do ii = 1, domain%nbound
      if ( domain%bc(ii)%f /= fout ) cycle
      ic = [ domain%bc(ii)%i, domain%bc(ii)%j, domain%bc(ii)%k ]
      exit_bc( ic(t1), ic(t2), domain%bc(ii)%b ) = ii
    enddo

  end subroutine Build_Exit_Map


  !> The temperature the gas leaves a line at: its outflow face's wall temperature
  !> of this stage, the exit cell's where no wall BC set one (a coupled face, 103,
  !> whose ghost is a copy of the cell).
  real(R8) function Exit_Temperature ( domain, b, b1, b2, i, j, k ) result ( Tf )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer, intent(in) :: b, b1, b2, i, j, k
    ! Local
    integer :: ii

    Tf = domain%blk(b)%T(i,j,k)
    ii = exit_bc(b1, b2, b)
    if ( ii > 0 ) then
      if ( domain%bcv(domain%bc(ii)%val)%Tw_face > 0.0d0 ) Tf = domain%bcv(domain%bc(ii)%val)%Tw_face
    endif

  end function Exit_Temperature


  !> Type-2 stage work: (a) the kinetics increments as
  !> Pyrolysis_Stage, then the gas-enthalpy flux div(h_g Gamma grad p) of the
  !> solved pressure into R (FUSS_Mod_Darcy) in place of the type-1 line
  !> integral, then (d) the budget sums with the gas leaving through the open
  !> faces (bc%mdot_pg, bc%edot_pg; bc order is the fixed order of bc.txt).
  subroutine Pyrolysis_Stage2 ( domain, i_rk )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_pyrolysis, obj_time_scheme, obj_darcy
    use FUSS_Lib_Pyrolysis,  only: Reaction_Rate, Advance_Reaction
    use FUSS_Lib_RK,         only: RK_stage
    use FUSS_Lib_BC_Fluxes,  only: Face_Index
    use FUSS_Mod_Darcy,      only: Darcy_Energy_Flux, Darcy_Is_Open, Darcy_Energy_Flux_TR
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer, intent(in) :: i_rk
    ! Local
    integer  :: b, i, j, k, r, m, n_rk, ii, Dir, Fi, Fj, Fk, lower, upper
    real(R8) :: dt, kap, T, A
    real(R8) :: sumR, sumS, sumQg, sumMg

    n_rk = obj_time_scheme%n_RK

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      !$omp do collapse(3) schedule(static) private(i,j,k,m,r,dt,T,kap)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        m  = nint( domain%blk(b)%matID(i,j,k) )
        dt = domain%blk(b)%dtlocal(i,j,k)
        T  = domain%blk(b)%T(i,j,k)
        do r = obj_pyrolysis%mat_sub_offset(m-1) + 1, obj_pyrolysis%mat_sub_offset(m)
          kap = Reaction_Rate( m, r, T )
          domain%blk(b)%dchi(r,i,j,k) = Advance_Reaction( domain%blk(b)%chiO(r,i,j,k), kap, obj_pyrolysis%reac(r)%m, dt ) &
                                      - domain%blk(b)%chiO(r,i,j,k)
        enddo
      enddo ; enddo ; enddo
      !$omp end do
    enddo

    ! tr-bdf2: the gas enthalpy flux of the b-weighted face flows of the TR-BDF2 step, h at the stage's pressure
    if ( obj_darcy%trbdf2 ) then
      call Darcy_Energy_Flux_TR( domain, i_rk )
    else
      call Darcy_Energy_Flux( domain )
    endif

    !$omp single
    if ( .not. allocated(bud) ) call Budget_Allocate ( domain%nb )
    upper = 0
    do b = 1, domain%nb
      lower = upper + 1
      upper = upper + sum( domain%n_bf(b,:) )
      if ( .not. is_local_block(b) ) cycle
      sumR = 0.0d0 ; sumS = 0.0d0 ; sumQg = 0.0d0 ; sumMg = 0.0d0
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        dt   = domain%blk(b)%dtlocal(i,j,k)
        sumR = sumR + domain%blk(b)%R(i,j,k) * dt
        sumS = sumS + domain%blk(b)%qvol(i,j,k) * domain%blk(b)%vol(i,j,k) * dt
      enddo ; enddo ; enddo
      ! the gas leaving through the block's open faces, in bc order (a block's
      ! records are contiguous, its faces 1..6 in turn)
      do ii = lower, upper
        if ( .not. Darcy_Is_Open( domain%bc(ii)%type ) ) cycle
        i = domain%bc(ii)%i ; j = domain%bc(ii)%j ; k = domain%bc(ii)%k
        call Face_Index( domain%bc(ii)%f, Dir, i, j, k, Fi, Fj, Fk )
        A  = domain%blk(b)%dir(Dir)%f(Fi,Fj,Fk)%A
        dt = domain%blk(b)%dtlocal(i,j,k)
        sumQg = sumQg + domain%bc(ii)%edot_pg * A * dt
        sumMg = sumMg + domain%bc(ii)%mdot_pg * A * dt
      enddo
      call Budget_Fold ( b, i_rk, n_rk, sumR, sumQg, sumMg, sumS )
    enddo
    !$omp end single

  end subroutine Pyrolysis_Stage2


  !> Budget accumulators back to their start-of-step values (saved at stage
  !> 1), for the second pass of a redone step (a new run's first
  !> step). Inside the parallel region.
  subroutine Pyrolysis_Budget_Rewind ()
    implicit none
    !$omp single
    if ( allocated(bud) ) bud = bud_n
    !$omp end single
  end subroutine Pyrolysis_Budget_Rewind


  !> The budget before the first evaluation of an open stage (serial; Mod_Explicit Stage_Keep): the
  !> stage's fold (Budget_Fold) must happen once, from these values, whatever the number of evaluations
  subroutine Pyrolysis_Budget_Keep ()
    implicit none
    bud_kept = allocated(bud)
    if ( bud_kept ) then
      bud_keep = bud
      bud_n_keep = bud_n
    endif
  end subroutine Pyrolysis_Budget_Keep


  !> The budget back to what Pyrolysis_Budget_Keep kept (serial), before a retry of the open stage; unallocated if it
  !> was then (the run's first stage: the next fold allocates it at 0)
  subroutine Pyrolysis_Budget_Restore ()
    implicit none
    if ( bud_kept ) then
      bud = bud_keep
      bud_n = bud_n_keep
    elseif ( allocated(bud) ) then
      deallocate ( bud, bud_n )
    endif
  end subroutine Pyrolysis_Budget_Restore


  !> Convergence-residual contribution of the reaction state: per block, the sum over
  !> cells and reactions of (chi - chiO)^2, added to that block's entry of res_block,
  !> which already holds Compute_Residual's sum of (T - TO)^2 over the block. Without
  !> it a run whose temperature is exactly constant -- the isothermal gate -- reports
  !> a zero residual at the first step and stops as converged while the reactions
  !> still advance. Per block: an entry of res_block comes from the one
  !> rank that holds the block, so Explicit_Step's reduce of res_block stays exact and
  !> the residual is the same at any rank count. Called outside the parallel region,
  !> like Compute_Residual.
  subroutine Pyrolysis_Residual ( domain, res_block )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    real(R8), intent(inout) :: res_block(:)   ! (domain%nb)
    ! Local
    integer  :: b, i, j, k, r
    real(R8) :: res

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      res = 0.0d0
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        do r = 1, size( domain%blk(b)%chi, 1 )
          res = res + ( domain%blk(b)%chi(r,i,j,k) - domain%blk(b)%chiO(r,i,j,k) )**2
        enddo
      enddo ; enddo ; enddo
      res_block(b) = res_block(b) + res
    enddo

  end subroutine Pyrolysis_Residual


  !> One line of OUTPUT/<prefix>energy-budget.txt: t E_tot M_s Q_out Q_gas_out
  !> M_gas_out Q_src (ES24.16). State sums in a fixed order on one thread, so
  !> the file is reproducible across thread counts like the solution; summed per
  !> block by the block's rank and added in block order on root, so it is
  !> the same at any rank count. Called on EVERY rank (the block
  !> sums travel to root, which writes), outside any parallel region: once at
  !> the end of setup and at every solution write.
  subroutine Write_Energy_Budget ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_pyrolysis, obj_sim_param, obj_darcy, obj_ablation, obj_mesh_motion
    use FUSS_Global_m,       only: FUSS_phase_prefix
    use FUSS_Lib_Pyrolysis,  only: Energy_Of, Energy_Of2
    use FUSS_Mod_MPI,        only: is_local_block, mpi_is_root, mpi_gather_block_columns
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    ! Local
    integer  :: b, i, j, k, m, u, ios
    real(R8) :: E_tot, M_s, V, M_g, G, Q_out, Q_gas_out, M_gas_out, Q_src, E_abl, M_abl, G_abl
    real(R8) :: col(10, domain%nb), tot(10)
    character(len=256) :: file
    logical  :: abl

    ! A receding ablating wall adds what its faces swept
    ! out, so the balances still close on a moving surface; every other run
    ! keeps its columns byte for byte.
    abl = obj_ablation%enabled .and. trim(obj_mesh_motion%law) == 'nodeshift'

    ! Every column per block: E_tot, M_s, M_g (type 2), the four accumulators and
    ! the three swept-out totals of the receding faces (Remap_Audit)
    if ( .not. allocated(bud) ) call Budget_Allocate ( domain%nb )
    if ( .not. allocated(obj_ablation%abl) ) then
      allocate( obj_ablation%abl(3, domain%nb) )
      obj_ablation%abl = 0.0d0
    endif
    col = 0.0d0
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      E_tot = 0.0d0 ; M_s = 0.0d0 ; M_g = 0.0d0
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        m = nint( domain%blk(b)%matID(i,j,k) )
        V = domain%blk(b)%vol(i,j,k)
        if ( obj_darcy%enabled ) then
          ! Type 2: E with the stored gas, and an eighth column M_g = sum
          ! V G (the stored gas mass), so that the type-2 mass balance
          ! M_s + M_g + M_gas_out = const can be checked.
          G = domain%blk(b)%eta_st(i,j,k) * domain%blk(b)%p_pg(i,j,k)
          E_tot = E_tot + V * Energy_Of2( m, domain%blk(b)%T(i,j,k), domain%blk(b)%chi(:,i,j,k), domain%blk(b)%p_pg(i,j,k), G )
          M_s   = M_s   + V * domain%blk(b)%rho_s(i,j,k)
          M_g   = M_g   + V * G
        else
          E_tot = E_tot + V * Energy_Of( m, domain%blk(b)%T(i,j,k), domain%blk(b)%chi(:,i,j,k), obj_pyrolysis%p_gas )
          M_s   = M_s   + V * domain%blk(b)%rho_s(i,j,k)
        endif
      enddo ; enddo ; enddo
      col(1:3, b)  = [ E_tot, M_s, M_g ]
      col(4:7, b)  = bud(1:4, b)
      col(8:10, b) = obj_ablation%abl(1:3, b)
    enddo
    call mpi_gather_block_columns ( col )
    if ( .not. mpi_is_root ) return
    tot = col(:, 1)
    do b = 2, domain%nb
      tot = tot + col(:, b)
    enddo
    E_tot = tot(1) ; M_s = tot(2) ; M_g = tot(3)
    Q_out = tot(4) ; Q_gas_out = tot(5) ; M_gas_out = tot(6) ; Q_src = tot(7)
    E_abl = tot(8) ; M_abl = tot(9) ; G_abl = tot(10)

    if ( obj_darcy%enabled ) then
      file = 'OUTPUT/'//trim(FUSS_phase_prefix)//'energy-budget.txt'
      if ( .not. budget_file_started ) then
        if ( obj_sim_param%newrun ) then
          open( newunit=u, file=trim(file), status='replace', action='write', iostat=ios )
          if ( ios == 0 .and. abl ) write(u,'(A)') '# t  E_tot  M_s  Q_out  Q_gas_out  M_gas_out  Q_src  M_g  E_abl  M_abl  G_abl   '// &
            '(SI; Q_* and *_abl count from the start of this run)'
          if ( ios == 0 .and. .not. abl ) write(u,'(A)') &
            '# t  E_tot  M_s  Q_out  Q_gas_out  M_gas_out  Q_src  M_g   (SI; Q_* count from the start of this run)'
        else
          open( newunit=u, file=trim(file), status='unknown', position='append', action='write', iostat=ios )
        endif
        budget_file_started = .true.
      else
        open( newunit=u, file=trim(file), status='old', position='append', action='write', iostat=ios )
      endif
      if ( ios /= 0 ) then
        write(*,'(A)') ' [ERROR] pyrolysis: cannot open '//trim(file)
        call fuss_abort ( 1 )
      endif
      if ( abl ) then
        write(u,'(11ES24.16)') domain%time, E_tot, M_s, Q_out, Q_gas_out, M_gas_out, Q_src, M_g, &
          E_abl, M_abl, G_abl
      else
        write(u,'(8ES24.16)') domain%time, E_tot, M_s, Q_out, Q_gas_out, M_gas_out, Q_src, M_g
      endif
      close(u)
      return
    endif

    file = 'OUTPUT/'//trim(FUSS_phase_prefix)//'energy-budget.txt'
    if ( .not. budget_file_started ) then
      if ( obj_sim_param%newrun ) then
        open( newunit=u, file=trim(file), status='replace', action='write', iostat=ios )
        if ( ios == 0 .and. abl ) write(u,'(A)') '# t  E_tot  M_s  Q_out  Q_gas_out  M_gas_out  Q_src  E_abl  M_abl   '// &
          '(SI; Q_* and *_abl count from the start of this run)'
        if ( ios == 0 .and. .not. abl ) write(u,'(A)') &
          '# t  E_tot  M_s  Q_out  Q_gas_out  M_gas_out  Q_src   (SI; Q_* count from the start of this run)'
      else
        open( newunit=u, file=trim(file), status='unknown', position='append', action='write', iostat=ios )
      endif
      budget_file_started = .true.
    else
      open( newunit=u, file=trim(file), status='old', position='append', action='write', iostat=ios )
    endif
    if ( ios /= 0 ) then
      write(*,'(A)') ' [ERROR] pyrolysis: cannot open '//trim(file)
      call fuss_abort ( 1 )
    endif
    if ( abl ) then
      write(u,'(9ES24.16)') domain%time, E_tot, M_s, Q_out, Q_gas_out, M_gas_out, Q_src, E_abl, M_abl
    else
      write(u,'(7ES24.16)') domain%time, E_tot, M_s, Q_out, Q_gas_out, M_gas_out, Q_src
    endif
    close(u)

  end subroutine Write_Energy_Budget

end module FUSS_Mod_Pyrolysis
