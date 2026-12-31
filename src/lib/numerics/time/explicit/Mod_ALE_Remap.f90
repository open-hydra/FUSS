!>@brief Conservative remap of the state onto the moved mesh (ALE).
!>
!> WHY A REMAP RATHER THAN AN EXTRA TERM IN THE RK STAGES
!> -----------------------------------------------------
!> The mesh moves ONCE per time step, but a Runge-Kutta step evaluates its
!> residual once per STAGE. Folding the swept-volume flux and the cell-volume
!> change into the stage residual therefore applies a per-step quantity three
!> times, each with a different RK weight and a different intermediate state.
!>
!> That was measured, not guessed: with the terms inside the RK stages, global
!> energy was off by 5.7e-4 relative and -- the diagnostic that settles it --
!> the error did NOT shrink when dt was halved or quartered at fixed end time
!> (5.678e-4, 5.719e-4, 5.740e-4). A temporal-consistency artifact would have
!> converged; a constant error means the accounting itself is wrong.
!>
!> Splitting the two operations fixes it exactly:
!>
!>   1. REMAP (here). Transfer the state from the old mesh to the new one:
!>
!>        q_new = [ q_old * V_old  +  sum_f q_f * dV_swept(f) ] / V_new
!>
!>      applied ONCE per step, outside the RK stages (first order in dt, which
!>      is O(h^2) on a refinement at fixed vnn: dt is the diffusion limit).
!>
!>   2. CONDUCT. The ordinary static-mesh Runge-Kutta step, on the new mesh,
!>      completely unchanged. This is why Lib_Newstate needs no ALE branch.
!>
!> THE FACE VALUE
!>
!>   q_f is the donor cell's limited linear reconstruction integrated over the
!>   swept slab: the donor D is the cell the face moves into (chosen on the
!>   sign of dV), and with r = |dV| / V_D^old the fraction of D swept,
!>
!>        q_f = q_D + s (1 - r)/2 delta_D ,   s = +1 at D's high face, -1 low,
!>
!>   delta_D the van Leer limited change across D along the face's grid line,
!>   in the volume coordinate (neighbour differences per unit old volume,
!>   times V_D: exact for a field linear in the volume coordinate, as on a
!>   line of cells of constant section; second order where the section
!>   varies). The PRIMITIVE
!>   state is reconstructed (T; under pyrolysis T, chi, p_pg, eta_st,
!>   eta_prev, T_prev) and the carried face values are built from it, so a
!>   ratio of carried quantities (eta_st = G / p, T of E and the masses) stays
!>   bounded. A wall face (301-307) carries the wall's own state both ways:
!>   its T_w (302: the set value; 306/307: the last balance's; a flux wall:
!>   the face temperature of its balance), and the wall cell's slope sees the
!>   wall through the ghost 2 T_w - T. A T_w the properties table cannot
!>   evaluate (outside [Tmin, Tmax)) is replaced by the cell's own temperature,
!>   with one notice by each process; the ghost keeps 2 T_w - T, since the
!>   clip keeps the wall cell's value at its other face between the cell and
!>   its neighbour, two cell values, so the table is never read outside it.
!>
!>   ORDER. Second order in the max norm where the reconstructed fields are
!>   monotone along the swept lines, or something diffuses them (conduction
!>   the temperature, the Darcy flow the gas): a replica of the scheme and the
!>   exact-solution gates (receding, receding_wave, linear_deform). At a
!>   smooth extremum of a field nothing diffuses, the limiter sets the slope
!>   to 0 as at any extremum: first order in the max norm there, second order
!>   in the mean (the gate seam_order's second leg, with the gas held still).
!>
!> PROPERTIES
!>
!>   Exactly conservative. Summing over cells, sum(V_new q_new) = sum(V_old
!>   q_old) + sum_cells sum_f q_f dV. Two cells sharing a face see equal and
!>   opposite dV (verified in test_morph_block to 2.4e-15) and, because the
!>   donor is selected on the SIGN of dV and both compute its reconstruction
!>   from the same values, they use the same q_f to round-off. The double sum
!>   therefore telescopes to zero over interior faces.
!>
!>   Free-stream preserving. For uniform q every slope is 0, q_f = q, and the
!>   bracket is q*(V_old + (V_new - V_old)) = q*V_new by the discrete GCL.
!>
!>   Inert when the mesh does not move: a cell whose six dV are 0 and whose
!>   volume did not change is skipped and keeps its state bit for bit.
module FUSS_Mod_ALE_Remap
  use FUSS_Mod_MPI, only: fuss_abort_in_thread
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none
  private
  public :: Remap_State_ALE, Remap_Pyrolysis_ALE
  public :: Remap_Columns_Setup, Remap_Column_Count, Remap_Common_Setup, Remap_Map_Count, Remap_Table_T_Inside

  ! ---- the pyrolysis remap: fixed slots of the
  ! per-cell remapped vector -- energy E, stored gas G (quasi-steady: the
  ! carry C), the intensive p_pg, eta_prev, T_prev, then the nsub sub-phase
  ! masses. Type 1 uses QE and the masses only. With time-scheme = tr-bdf2: p_prev and eta_st_prev in the two
  ! slots after the masses, QPP = nqm + 1 and QESP = nqm + 2 (nqm = QM - 1 + nsub, the last mass): every slice that
  ! means the masses ends at nqm, never at nq (Convert_Chi_From/To, Remap_Audit, the swept-out solid M_abl).
  integer, parameter :: QE = 1, QG = 2, QP = 3, QEP = 4, QTP = 5, QM = 6
  integer, parameter :: MAXSUB = 64                  ! sub-phases the fixed-size work vectors hold
  real(R8), allocatable, save :: qo(:,:,:,:), qn(:,:,:,:), qwall(:,:)
  logical,  allocatable, save :: moved(:,:,:)
  !> per block, the bc index of the 306 face of a cell on the receding face
  type :: map306_t
    integer, allocatable :: idx(:,:,:)
  end type map306_t
  type(map306_t), allocatable, save :: map306(:)
  integer, allocatable, save :: f306(:)              ! the receding face id of a block, 0 = none
  integer, allocatable, save :: ord306(:)            ! a 306 record's ordinal among the 306 records (qwall's column)
  integer, save :: n306 = 0                          ! the number of 306 records
  ! ---- the reconstruction
  !> per bc record, its column in the remaps' per-face work arrays (Remap_Columns_Setup): the walls (301-307) of this
  !> rank's blocks first (twall; the pyrolysis remap's qwall, wwall and qface), then its shared faces (qface only); 0
  !> for any other record; nwall and ncol count the two
  integer, allocatable, save :: lrec(:)
  integer, save :: nwall = 0, ncol = 0
  !> the boundary's own temperature of every wall face (301-307) of this rank at t_n (Wall_States), by lrec; -1 elsewhere
  real(R8), allocatable, save :: twall(:)
  !> a wall temperature the properties table cannot evaluate was met by the conduction remap (Wall_Table_Fallback): its
  !> notice is printed once by each process
  logical, save :: table_note = .false.
  !> per block of this rank and block face that holds records of this rank, the bc index of each cell of the face by
  !> its two tangential indices (0: none); no map for a face without such a record (the k faces of a 2-D block)
  type :: facemap_t
    integer, allocatable :: idx(:,:)
  end type facemap_t
  type :: blkmap_t
    type(facemap_t) :: f(6)
  end type blkmap_t
  type(blkmap_t), allocatable, save :: bmap(:)

contains

  !> Conservative transfer of the state onto the moved mesh.
  !>
  !> Call ONCE per time step, after the mesh has moved and before Copy_State,
  !> from inside an OpenMP parallel region (it uses `!$omp do`).
  !>
  !> The ghost temperatures must already be those of t_n (Fill_Ghost_Cell, just
  !> before): a connection's ghosts are the other block's cells, a wall's
  !> 2 T_w - T, any other face's the mirrored cell. The face values are the
  !> donor's reconstruction (module header); a wall face carries the wall's own
  !> T_w both ways (Wall_States; a receding 306 face: the T_w of its last
  !> balance, the cell's own before any balance). A T_w the properties table
  !> cannot evaluate is replaced by the cell's own temperature before the
  !> passes (Wall_Table_Fallback, one notice by each process).
  subroutine Remap_State_ALE ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_mesh_motion, obj_table
    use FUSS_Lib_Solid,      only: co_H, co_T
    use FUSS_Mod_MPI,        only: is_local_block, fuss_abort_in_thread
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: i, j, k, b, f, d, sf, ib
    real(R8) :: h, h_f, hsum, dV, vnew, vold, r, fac, T_f, sl
    real(R8) :: Tm, Tc, Tp, vm, vc, vp, mm, mc, mp
    logical  :: ghostmean

    if ( .not. obj_mesh_motion%enabled ) return

    !$omp single
    call Remap_Common_Setup ( domain )
    !$omp end single

    ! the boundary's own temperature of every wall face, at t_n (an omp do: every thread)
    call Wall_States ( domain )
    ! a T_w the properties table cannot evaluate: the face carries the cell's own temperature, with one notice by each
    ! process. One thread, after the barrier that ends Wall_States' loop; the barrier that ends the single construct
    ! holds every thread until twall is final (the passes below only read it)
    !$omp single
    call Wall_Table_Fallback ( domain )
    !$omp end single

    ! TEST ONLY remap-no-reconstruction: every slope 0, the donor's mean (first order; the red control)
    fac = 0.5d0
    if ( obj_mesh_motion%remap_no_reconstruction ) fac = 0.0d0

    do b = 1, domain%nb
      if (.not. is_local_block(b)) cycle

      ! PASS 1 -- the remapped volumetric enthalpy of every moved cell, parked
      ! in TO. Reading T and writing TO keeps every cell's donor lookup on the
      ! SAME pre-remap state; writing T in place here would let a cell see its
      ! neighbour's already-remapped value, the two sides of a face would
      ! disagree on the face value, and conservation would break.
      ! (TO is free: Copy_State overwrites it immediately after this routine.)
      !$omp do collapse(3) schedule(static) &
      !$omp&   private(i,j,k,f,d,sf,ib,h,h_f,hsum,dV,vnew,vold,r,T_f,sl,Tm,Tc,Tp,vm,vc,vp,mm,mc,mp,ghostmean)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)

        vnew = domain%blk(b)%vol(i,j,k)
        vold = domain%blk(b)%vol_old(i,j,k)
        moved(i,j,k) = any( domain%blk(b)%dV_swept(1:6,i,j,k) /= 0.0d0 ) .or. ( vnew /= vold )
        if ( .not. moved(i,j,k) ) cycle

        call co_H( domain%blk(b)%matID(i,j,k), domain%blk(b)%T(i,j,k), h )
        hsum = h * vold

        do f = 1, 6
          dV = domain%blk(b)%dV_swept(f,i,j,k)
          if ( dV == 0.0d0 ) cycle
          d  = ( f + 1 ) / 2
          sf = 2 * mod( f + 1, 2 ) - 1                 ! -1: a low face (odd f), +1: a high face
          ib = Face_Record ( b, domain%blk(b)%dim, i, j, k, d, sf )

          if ( ib > 0 ) then
            if ( domain%bc(ib)%type >= 301 .and. domain%bc(ib)%type <= 307 ) then
              ! a wall: its own temperature, swept in or out
              call co_H( domain%blk(b)%matID(i,j,k), twall(lrec(ib)), h_f )
              hsum = hsum + h_f * dV
              cycle
            endif
          endif

          if ( dV > 0.0d0 ) then
            ! Face swept outward: the volume gained used to belong to the cell
            ! across the face (the donor, sf away; the face is its side -sf).
            call Line_T ( domain, b, i, j, k, d, sf, Tc, mc, vc )
            ghostmean = ( ib < 0 )                     ! a null face (no record)
            if ( ib > 0 ) ghostmean = ( domain%bc(ib)%type /= 101 )
            if ( ghostmean ) then
              T_f = Tc                                 ! symmetry, null, chimera, coupled: the ghost's mean
            else
              call Line_T ( domain, b, i, j, k, d, sf - 1, Tm, mm, vm )
              call Line_T ( domain, b, i, j, k, d, sf + 1, Tp, mp, vp )
              sl  = Recon_Slope ( Tm, Tc, Tp, vm, vc, vp )
              r   = dV / vc
              T_f = Tc - sf * fac * ( 1.0d0 - r ) * sl
            endif
            call co_H( mc, T_f, h_f )
          else
            ! Face swept inward: this cell loses volume, carrying its own
            ! reconstruction over the slab it loses (the face is its side sf).
            call Line_T ( domain, b, i, j, k, d, -1, Tm, mm, vm )
            call Line_T ( domain, b, i, j, k, d,  1, Tp, mp, vp )
            sl  = Recon_Slope ( Tm, domain%blk(b)%T(i,j,k), Tp, vm, vold, vp )
            r   = -dV / vold
            T_f = domain%blk(b)%T(i,j,k) + sf * fac * ( 1.0d0 - r ) * sl
            call co_H( domain%blk(b)%matID(i,j,k), T_f, h_f )
          endif

          hsum = hsum + h_f * dV
        enddo

        domain%blk(b)%TO(i,j,k) = hsum / vnew

      enddo; enddo; enddo
      !$omp end do

      ! PASS 2 -- convert back to temperature (the moved cells).
      !$omp do collapse(3) schedule(static) private(i,j,k)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        if ( .not. moved(i,j,k) ) cycle
        call co_T( domain%blk(b)%matID(i,j,k), domain%blk(b)%TO(i,j,k), &
                   domain%blk(b)%T(i,j,k) )
        ! co_T extrapolates an enthalpy outside the table (upstream f3401c5) and leaves the stop to
        ! Check_And_Fix_State, which the stages reach only after reading co_Kappa(T): stop here, as
        ! co_T did before (exit code 1; the master stops the run after the parallel region, and until
        ! then T is the table's edge, so the lookups of the rest of the step stay inside it)
        if ( isnan(domain%blk(b)%T(i,j,k)) .or. domain%blk(b)%T(i,j,k) <  real(obj_table%Tmin, R8) &
                                           .or. domain%blk(b)%T(i,j,k) >= real(obj_table%Tmax, R8) ) then
          write(*,'(A,4I6,ES24.15)') ' [ERROR] remapped enthalpy outside the properties table: b, i, j, k, h = ', &
            b, i, j, k, domain%blk(b)%TO(i,j,k)
          call fuss_abort_in_thread ( 1, can_continue = .true. )
          if ( domain%blk(b)%T(i,j,k) >= real(obj_table%Tmax, R8) ) then
            domain%blk(b)%T(i,j,k) = real(obj_table%Tmax - 1, R8)
          else
            domain%blk(b)%T(i,j,k) = real(obj_table%Tmin, R8)
          endif
        endif
      enddo; enddo; enddo
      !$omp end do

    enddo

  end subroutine Remap_State_ALE


  !> The pyrolysis state onto the moved mesh (phases 1-2;
  !> phase 0, the T^(n-1) shift, is Darcy_Shift_History before the call).
  !> Inside the parallel region, once per step, before Copy_State; law =
  !> nodeshift only (Check_Pyrolysis_Compatibility guard 6).
  !>
  !> Phase 1 evaluates the remapped vector of every MOVED cell from the
  !> pre-remap state only: q_new = [q_old V_old + sum_f q_up dV_f] / V_new,
  !> q_up = the neighbour's q_old for dV_f > 0 across an interior face, the
  !> cell's own q_old at every block-boundary face (no ghost value enters),
  !> and on the receding 306 face (dV_f < 0) the WALL state (as built): the
  !> cell's masses and histories with E taken
  !> at the wall temperature T_w and the env's p_w, and the stored gas
  !> eta_st p_w (quasi-steady: (eta_st - eta_prev) p_w). A cell whose six
  !> dV_swept are exactly 0 and whose volume did not change is skipped and
  !> keeps its state bit for bit. Phase 2 recovers, in this order: chi from
  !> the masses, p_pg, eta_prev, T_prev, eta_st = G/p_pg (quasi-steady
  !> eta_prev + C/p_pg), T last (one bracketed Newton), then the solid caches.
  !>
  !> Between the phases, single-threaded and in the fixed order (k, j, i,
  !> face), the conservation audit: for E, the total sub-phase
  !> mass and (type 2) G, sum q_new V_new - sum q_old V_old must equal the sum
  !> of q_up dV_f over the block-boundary faces, the values the remap used, to
  !> 1e-14 of sum |q_old| V_old -- else the run stops (exit code 1).
  subroutine Remap_Pyrolysis_ALE ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_pyrolysis, obj_darcy
    use FUSS_Mod_Pyrolysis,  only: Convert_T_To, Convert_T_From, Convert_Chi_To, Convert_Chi_From
    use FUSS_Lib_Pyrolysis,  only: Energy_Of, Energy_Of2, Solid_State
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: b, i, j, k, f, ii, jj, kk, nq, nsub, ib, m, nqm, QPP, QESP
    real(R8) :: acc(QM + 1 + MAXSUB), qup(QM + 1 + MAXSUB), dV, vnew, vold, tau, eps_pg
    logical  :: type2, qs, interior, trh

    nsub  = obj_pyrolysis%nsub
    nqm   = QM - 1 + nsub
    nq    = nqm
    trh   = obj_darcy%trbdf2
    if ( trh ) nq = nqm + 2
    QPP   = nqm + 1 ; QESP = nqm + 2
    type2 = obj_darcy%enabled
    qs    = type2 .and. obj_darcy%quasi_steady

    !$omp single
    call Remap_Setup ( domain, nq, nqm )
    !$omp end single

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      ! The block is named in full, domain%blk(b), inside the worksharing constructs below and not through an
      ! ASSOCIATE name: ifx (2023.1, 2024.1.0) with OpenMP takes an associate name established outside an orphaned
      ! construct to designate an undefined object inside it (OpenMP predetermines such a name shared).

      ! PHASE 1a -- the pre-remap vector of every cell
      !$omp do collapse(3) schedule(static) private(i,j,k)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        call State_To_Q ( domain%blk(b), i, j, k, qo(1:nq,i,j,k) )
      enddo ; enddo ; enddo
      !$omp end do

      ! the wall state of every 306 face of this block
      !$omp single
      do ib = 1, domain%nbound
        if ( domain%bc(ib)%type /= 306 .or. domain%bc(ib)%b /= b ) cycle
        call Wall_Q ( domain%blk(b), domain%bc(ib), qwall(1:nq,ord306(ib)) )
      enddo
      !$omp end single

      ! PHASE 1b -- the donor-cell sums of the moved cells
      !$omp do collapse(3) schedule(static) private(i,j,k,f,ii,jj,kk,acc,qup,dV,vnew,vold,interior,ib)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        vnew = domain%blk(b)%vol(i,j,k)
        vold = domain%blk(b)%vol_old(i,j,k)
        moved(i,j,k) = any( domain%blk(b)%dV_swept(1:6,i,j,k) /= 0.0d0 ) .or. ( vnew /= vold )
        if ( .not. moved(i,j,k) ) cycle
        acc(1:nq) = qo(1:nq,i,j,k) * vold
        do f = 1, 6
          dV = domain%blk(b)%dV_swept(f,i,j,k)
          if ( dV == 0.0d0 ) cycle
          call Face_Neighbour ( domain%blk(b)%dim, i, j, k, f, ii, jj, kk, interior )
          ib = 0
          if ( dV > 0.0d0 .and. interior ) then
            qup(1:nq) = qo(1:nq,ii,jj,kk)
          else
            qup(1:nq) = qo(1:nq,i,j,k)
            if ( dV < 0.0d0 .and. .not. interior ) then
              if ( f == f306(b) ) ib = map306(b)%idx(i,j,k)
              if ( ib > 0 ) qup(1:nq) = qwall(1:nq,ord306(ib))
            endif
          endif
          acc(1:nq) = acc(1:nq) + qup(1:nq) * dV
        enddo
        qn(1:nq,i,j,k) = acc(1:nq) / vnew
      enddo ; enddo ; enddo
      !$omp end do

      ! the conservation audit and the swept-out totals (serial, fixed order)
      !$omp single
      call Remap_Audit ( domain, b, nqm )   ! the masses are its slices QM:nqm (the tr-bdf2 slots follow)
      !$omp end single

      ! PHASE 2 -- recovery of the moved cells, in the fixed order
      !$omp do collapse(3) schedule(static) private(i,j,k,m,tau,eps_pg)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        if ( .not. moved(i,j,k) ) cycle
        call Convert_Chi_From ( domain%blk(b), i, j, k, qn(QM:nqm,i,j,k) )
        if ( type2 ) then
          domain%blk(b)%p_pg(i,j,k)     = qn(QP,i,j,k)
          domain%blk(b)%eta_prev(i,j,k) = qn(QEP,i,j,k)
          domain%blk(b)%T_prev(i,j,k)   = qn(QTP,i,j,k)
          if ( trh ) then
            domain%blk(b)%p_prev(i,j,k)      = qn(QPP,i,j,k)
            domain%blk(b)%eta_st_prev(i,j,k) = qn(QESP,i,j,k)
          endif
          if ( qs ) then
            domain%blk(b)%eta_st(i,j,k) = domain%blk(b)%eta_prev(i,j,k) + qn(QG,i,j,k) / qn(QP,i,j,k)
          else
            domain%blk(b)%eta_st(i,j,k) = qn(QG,i,j,k) / qn(QP,i,j,k)
          endif
        endif
        call Convert_T_From ( domain%blk(b), i, j, k, qn(QE:QE,i,j,k) )
        m = nint( domain%blk(b)%matID(i,j,k) )
        call Solid_State ( m, domain%blk(b)%T(i,j,k), domain%blk(b)%chi(:,i,j,k), domain%blk(b)%rho_s(i,j,k), &
                           domain%blk(b)%cp_s(i,j,k), domain%blk(b)%k_s(i,j,k), tau, eps_pg )
      enddo ; enddo ; enddo
      !$omp end do

    enddo

  contains

    !> The pre-remap vector of cell (i, j, k): energy, masses and (type 2) the gas state.
    subroutine State_To_Q ( bk, ic, jc, kc, q )
      type(FUSS_block_type), intent(inout) :: bk
      integer,  intent(in)  :: ic, jc, kc
      real(R8), intent(out) :: q(:)
      q = 0.0d0
      call Convert_Chi_To ( bk, ic, jc, kc, q(QM:nqm) )
      call Convert_T_To   ( bk, ic, jc, kc, q(QE:QE) )
      if ( type2 ) then
        q(QP)  = bk%p_pg(ic,jc,kc)
        q(QEP) = bk%eta_prev(ic,jc,kc)
        q(QTP) = bk%T_prev(ic,jc,kc)
        if ( trh ) then
          q(QPP)  = bk%p_prev(ic,jc,kc)
          q(QESP) = bk%eta_st_prev(ic,jc,kc)
        endif
        if ( qs ) then
          q(QG) = ( bk%eta_st(ic,jc,kc) - bk%eta_prev(ic,jc,kc) ) * bk%p_pg(ic,jc,kc)
        else
          q(QG) = bk%eta_st(ic,jc,kc) * bk%p_pg(ic,jc,kc)
        endif
      endif
    end subroutine State_To_Q

    !> The state a receding 306 face sweeps out of its cell: the cell's
    !> vector with E at (T_w, p_w) and the stored gas at p_w.
    subroutine Wall_Q ( bk, bcf, q )
      type(FUSS_block_type), intent(inout) :: bk
      type(FUSS_bc_type),    intent(in)    :: bcf
      real(R8), intent(out) :: q(:)
      real(R8) :: Tw
      integer  :: mm
      q = qo(1:nq,bcf%i,bcf%j,bcf%k)
      mm = nint( bk%matID(bcf%i,bcf%j,bcf%k) )
      Tw = domain%bca(bcf%aux)%Tw_prev
      if ( .not. ( Tw > 0.0d0 ) ) Tw = bk%T(bcf%i,bcf%j,bcf%k)
      if ( type2 ) then
        q(QP) = bcf%pw
        ! tr-bdf2: the wall's p one step before (qst(1) = p_w at t^n); QESP: the cell's
        if ( trh ) q(QPP) = domain%bctr(bcf%tro)%qst(1)
        if ( qs ) then
          q(QG) = ( bk%eta_st(bcf%i,bcf%j,bcf%k) - bk%eta_prev(bcf%i,bcf%j,bcf%k) ) * bcf%pw
        else
          q(QG) = bk%eta_st(bcf%i,bcf%j,bcf%k) * bcf%pw
        endif
        q(QE) = Energy_Of2( mm, Tw, bk%chi(:,bcf%i,bcf%j,bcf%k), bcf%pw, bk%eta_st(bcf%i,bcf%j,bcf%k) * bcf%pw )
      else
        q(QE) = Energy_Of( mm, Tw, bk%chi(:,bcf%i,bcf%j,bcf%k), obj_pyrolysis%p_gas )
      endif
    end subroutine Wall_Q

  end subroutine Remap_Pyrolysis_ALE


  !> (ii, jj, kk) across face f of cell (i, j, k), and whether that cell is
  !> in the block (an interior face) or beyond it (a block-boundary face).
  pure subroutine Face_Neighbour ( d, i, j, k, f, ii, jj, kk, interior )
    integer, intent(in)  :: d(3), i, j, k, f
    integer, intent(out) :: ii, jj, kk
    logical, intent(out) :: interior
    ii = i ; jj = j ; kk = k
    select case ( f )
      case (1) ; ii = i - 1
      case (2) ; ii = i + 1
      case (3) ; jj = j - 1
      case (4) ; jj = j + 1
      case (5) ; kk = k - 1
      case (6) ; kk = k + 1
    end select
    interior = ii >= 1 .and. ii <= d(1) .and. jj >= 1 .and. jj <= d(2) .and. kk >= 1 .and. kk <= d(3)
  end subroutine Face_Neighbour


  !> Once (single thread): the work arrays, sized by this rank's blocks (the remap runs over them only), and the
  !> 306 face map.
  subroutine Remap_Setup ( domain, nq, nqm )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_ablation
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer, intent(in) :: nq, nqm
    integer :: b, n(3)

    if ( allocated(qo) ) return
    if ( nqm > QM - 1 + MAXSUB ) then
      write(*,'(A,I0,A,I0)') ' [ERROR] pyrolysis remap: more than ', MAXSUB, ' sub-phases (reactions): ', nqm - QM + 1
#ifdef USE_MPI
      call fuss_abort_in_thread ( 1 )   ! with MPI; the line below is then not reached
#endif
      error stop 1
    endif
    n = 0
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      n = max( n, domain%blk(b)%dim )
    enddo
    allocate( qo(nq, n(1), n(2), n(3)), qn(nq, n(1), n(2), n(3)), moved(n(1), n(2), n(3)) )
    call Map306_Setup ( domain )
    allocate( qwall(nq, max(n306, 1)) )         ! one column per 306 record (ord306)
    qwall = 0.0d0
    if ( .not. allocated(obj_ablation%abl) ) then
      allocate( obj_ablation%abl(3, domain%nb) )
      obj_ablation%abl = 0.0d0
    endif
  end subroutine Remap_Setup


  !> Once (single thread): per block, the receding 306 face id (0 = none)
  !> and, for a block of this rank that has one, the bc index of the 306 face of
  !> each cell on it (both remaps, which run over this rank's blocks; idx is read
  !> only where f == f306(b) > 0); the ordinal of each 306 record among them
  !> (ord306, n306).
  subroutine Map306_Setup ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer :: b, ib

    if ( allocated(f306) ) return
    allocate( map306(domain%nb), f306(domain%nb), ord306(max(domain%nbound, 1)) )
    f306 = 0 ; ord306 = 0 ; n306 = 0
    do ib = 1, domain%nbound
      if ( domain%bc(ib)%type /= 306 ) cycle
      f306(domain%bc(ib)%b) = domain%bc(ib)%f
      n306 = n306 + 1
      ord306(ib) = n306
    enddo
    do b = 1, domain%nb
      if ( f306(b) == 0 ) cycle
      if ( .not. is_local_block(b) ) cycle
      allocate( map306(b)%idx(domain%blk(b)%dim(1), domain%blk(b)%dim(2), domain%blk(b)%dim(3)) )
      map306(b)%idx = 0
    enddo
    do ib = 1, domain%nbound
      if ( domain%bc(ib)%type /= 306 ) cycle
      b = domain%bc(ib)%b
      if ( .not. is_local_block(b) ) cycle
      map306(b)%idx(domain%bc(ib)%i, domain%bc(ib)%j, domain%bc(ib)%k) = ib
    enddo
  end subroutine Map306_Setup


  !> The conservation audit of one block's remap and the swept-out
  !> totals of its 306 faces. Single thread, fixed order. The audit checks
  !> what the remap carries -- E, the reactive masses F (1 - chi) and G --
  !> exactly; the swept-out solid M_abl adds the non-reacting part rho_c of
  !> the material (rho_s = rho_c + sum F (1 - chi), Solid_State), so that
  !> M_s + M_abl of energy-budget.txt closes. Under quasi-steady G is the
  !> carry, the only stored gas the mass balance holds.
  subroutine Remap_Audit ( domain, b, nq )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy, obj_ablation, obj_pyrolysis
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer, intent(in) :: b, nq
    integer  :: i, j, k, f, ii, jj, kk, ib, a
    real(R8) :: lhs(3), rhs(3), scale(3), qa(3), qb(3), qu(3), dV, tol
    logical  :: interior
    character(len=14), parameter :: names(3) = [ 'energy        ', 'reactive solid', 'gas           ' ]

    lhs = 0.0d0 ; rhs = 0.0d0 ; scale = 0.0d0
    associate ( blk => domain%blk(b) )
    do k = 1, blk%dim(3)
    do j = 1, blk%dim(2)
    do i = 1, blk%dim(1)
      qb = [ qo(QE,i,j,k), sum( qo(QM:nq,i,j,k) ), qo(QG,i,j,k) ]
      qa = qb
      if ( moved(i,j,k) ) qa = [ qn(QE,i,j,k), sum( qn(QM:nq,i,j,k) ), qn(QG,i,j,k) ]
      lhs   = lhs + qa * blk%vol(i,j,k) - qb * blk%vol_old(i,j,k)
      scale = scale + abs( qb ) * blk%vol_old(i,j,k)
      if ( .not. moved(i,j,k) ) cycle
      do f = 1, 6
        dV = blk%dV_swept(f,i,j,k)
        if ( dV == 0.0d0 ) cycle
        call Face_Neighbour ( blk%dim, i, j, k, f, ii, jj, kk, interior )
        if ( interior ) cycle
        qu = qb
        ib = 0
        if ( dV < 0.0d0 .and. f == f306(b) ) ib = map306(b)%idx(i,j,k)
        if ( ib > 0 ) then
          qu = [ qwall(QE,ord306(ib)), sum( qwall(QM:nq,ord306(ib)) ), qwall(QG,ord306(ib)) ]
          obj_ablation%abl(1,b) = obj_ablation%abl(1,b) - qu(1) * dV
          obj_ablation%abl(2,b) = obj_ablation%abl(2,b) - &
            ( obj_pyrolysis%mat(nint(blk%matID(i,j,k)))%rho_c + qu(2) ) * dV
          obj_ablation%abl(3,b) = obj_ablation%abl(3,b) - qu(3) * dV
        endif
        rhs = rhs + qu * dV
      enddo
    enddo ; enddo ; enddo
    end associate

    do a = 1, 3
      if ( a == 3 .and. .not. obj_darcy%enabled ) cycle
      tol = 1.0d-14 * scale(a)
      if ( abs( lhs(a) - rhs(a) ) > tol ) then
        write(*,'(A)') ' [ERROR] remap conservation: the '//trim(names(a))//' remapped in block '// &
          trim(adjustl(itoa(b)))//' does not balance its block-boundary sweeps'
        write(*,'(A,ES12.4,A,ES12.4,A,ES12.4)') '         sum q_new V_new - sum q_old V_old = ', lhs(a), &
          ', sum of boundary sweeps = ', rhs(a), ', tolerance ', tol
#ifdef USE_MPI
        call fuss_abort_in_thread ( 1 )   ! with MPI; the line below is then not reached
#endif
        error stop 1
      endif
    enddo

  contains

    function itoa ( n ) result ( s )
      integer, intent(in) :: n
      character(len=12) :: s
      write(s,'(I0)') n
    end function itoa

  end subroutine Remap_Audit


  ! ---- the reconstruction ------------------------------------------------------------------------------

  !> Once (single thread), for the blocks of this rank, which both remaps walk: the moved-cell flags, the columns of
  !> the per-face work arrays (lrec and the wall temperatures, Remap_Columns_Setup), and the face map of each block
  !> (the bc index of each cell of each block face).
  subroutine Remap_Common_Setup ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer :: b, ib, ii, f, n(3), t(2)
    logical, allocatable :: has(:,:)

    if ( allocated(bmap) ) return
    n = 0
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      n = max( n, domain%blk(b)%dim )
    enddo
    if ( .not. allocated(moved) ) allocate( moved(n(1), n(2), n(3)) )
    call Remap_Columns_Setup ( domain )
    ! a map only for a block face that holds a record of this rank (the null faces, kept apart from the records, have
    ! none: the k faces of a 2-D block); Face_Record answers -1 on a face without a map
    allocate( bmap(domain%nb), has(6, domain%nb) )
    has = .false.
    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      has(domain%bc(ib)%f, domain%bc(ib)%b) = .true.
    enddo
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      associate ( dm => domain%blk(b)%dim )
      do f = 1, 6
        if ( .not. has(f,b) ) cycle
        select case ( ( f + 1 ) / 2 )
          case (1)     ; allocate( bmap(b)%f(f)%idx(dm(2), dm(3)) )
          case (2)     ; allocate( bmap(b)%f(f)%idx(dm(1), dm(3)) )
          case default ; allocate( bmap(b)%f(f)%idx(dm(1), dm(2)) )
        end select
        bmap(b)%f(f)%idx = 0
      enddo
      end associate
    enddo
    deallocate( has )
    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      b  = domain%bc(ib)%b
      f  = domain%bc(ib)%f
      t  = Tang ( f, domain%bc(ib)%i, domain%bc(ib)%j, domain%bc(ib)%k )
      bmap(b)%f(f)%idx(t(1), t(2)) = ib
    enddo
  end subroutine Remap_Common_Setup

  !> The face maps Remap_Common_Setup allocated over the blocks of this rank: one per block face that holds a record
  !> of this rank.
  subroutine Remap_Map_Count ( nmap )
    implicit none
    integer, intent(out) :: nmap
    integer :: b, f
    nmap = 0
    if ( .not. allocated(bmap) ) return
    do b = 1, size(bmap)
      do f = 1, 6
        if ( allocated( bmap(b)%f(f)%idx ) ) nmap = nmap + 1
      enddo
    enddo
  end subroutine Remap_Map_Count

  !> The columns of the remaps' per-face work arrays (lrec, by bc record): one per wall face (301-307) of this rank's
  !> blocks first (twall, qwall, wwall, qface), then one per shared face (101; a periodic face 201 is one; qface only),
  !> in the order of the rank's records; 0 for any other record (a null, symmetry, open or coupled face carries the
  !> cell's own state and needs none). nwall and ncol count them. Called by Remap_Common_Setup; a second call starts
  !> again.
  subroutine Remap_Columns_Setup ( domain )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer :: ii, ib

    if ( allocated(lrec) )  deallocate( lrec )
    if ( allocated(twall) ) deallocate( twall )
    allocate( lrec(max(domain%nbound, 1)) )
    lrec  = 0
    nwall = 0
    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      if ( domain%bc(ib)%type >= 301 .and. domain%bc(ib)%type <= 307 ) then
        nwall    = nwall + 1
        lrec(ib) = nwall
      endif
    enddo
    ncol = nwall
    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      if ( domain%bc(ib)%type == 101 ) then
        ncol     = ncol + 1
        lrec(ib) = ncol
      endif
    enddo
    allocate( twall(max(nwall, 1)) )
    twall = -1.0d0
  end subroutine Remap_Columns_Setup

  !> The columns Remap_Columns_Setup made (walls, walls and shared faces) and the columns twall holds (0 when it is
  !> not allocated).
  subroutine Remap_Column_Count ( nwall_, ncol_, ntwall )
    implicit none
    integer, intent(out) :: nwall_, ncol_, ntwall
    nwall_ = nwall
    ncol_  = ncol
    ntwall = 0
    if ( allocated(twall) ) ntwall = size(twall)
  end subroutine Remap_Column_Count


  !> The two tangential indices of cell (i, j, k) on block face f: (j, k) on an i face, (i, k) on a j face, (i, j) on a
  !> k face.
  pure function Tang ( f, i, j, k ) result ( t )
    integer, intent(in) :: f, i, j, k
    integer :: t(2)
    select case ( ( f + 1 ) / 2 )
      case (1) ; t = [ j, k ]
      case (2) ; t = [ i, k ]
      case default ; t = [ i, j ]
    end select
  end function Tang


  !> The bc index of the face of cell (i, j, k) of block b on side s (-1 low, +1 high) of direction d when that face is
  !> a block face with a record; -1 for a block face without one (a null face of bc.txt: a face of the direction a
  !> 2-D mesh does not resolve, kept apart from the records; a face with no record of this rank has no map); 0 for an
  !> interior face.
  function Face_Record ( b, dm, i, j, k, d, s ) result ( ib )
    integer, intent(in) :: b, dm(3), i, j, k, d, s
    integer :: ib, c(3), f, t(2)
    ib = 0
    c = [ i, j, k ]
    if ( s < 0 .and. c(d) > 1 ) return
    if ( s > 0 .and. c(d) < dm(d) ) return
    f = 2 * d - merge( 1, 0, s < 0 )
    ib = -1
    if ( .not. allocated( bmap(b)%f(f)%idx ) ) return    ! no record of this rank on the face: no map
    t = Tang ( f, i, j, k )
    ib = bmap(b)%f(f)%idx( t(1), t(2) )
    if ( ib == 0 ) ib = -1
  end function Face_Record


  !> The boundary's own temperature of every local wall face (301-307) at t_n, as Ghost_Wall computes it:
  !> 302 its T_w, 306/307 the T_w of the last converged balance (the cell's T before any balance), a flux wall (301,
  !> 303-305) the face temperature of its balance on the current state. The time tables of 301/302 are evaluated at
  !> domain%time = t_n first (Fill_Ghost_Cell does the same before the legacy remap; the pyrolysis branch fills no
  !> ghost before its remap; the first RK stage sets the same values again). Inside the parallel region (omp do).
  subroutine Wall_States ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Lib_BC_Fluxes_Wall, only: Wall_Temperature
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer  :: ii, ib, a
    real(R8) :: Tw, q_in

    !$omp do schedule(static) private(ii, ib, a, Tw, q_in)
    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      if ( domain%bc(ib)%type < 301 .or. domain%bc(ib)%type > 307 ) cycle
      a = domain%bc(ib)%aux
      if ( domain%bc(ib)%type >= 306 ) then
        ! an ablating wall (its row of the ablating walls): the T_w of its last balance, the cell's T before any
        Tw = domain%bca(a)%Tw_prev
        if ( .not. ( Tw > 0.0d0 ) ) Tw = domain%blk( domain%bc(ib)%b )%T( domain%bc(ib)%i, domain%bc(ib)%j, domain%bc(ib)%k )
        twall(lrec(ib)) = Tw
        cycle
      endif
      ! a wall 301-305 (its row of the walls): the time table at t_n, then the face temperature of its balance
      if ( domain%bcw(a)%BCtime%exists ) then
        if ( domain%bc(ib)%type == 301 ) domain%bcw(a)%qw = domain%bcw(a)%BCtime%update( domain%time )
        if ( domain%bc(ib)%type == 302 ) domain%bcw(a)%Tw = domain%bcw(a)%BCtime%update( domain%time )
      endif
      call Wall_Temperature ( domain%bc(ib)%i, domain%bc(ib)%j, domain%bc(ib)%k, domain%bc(ib)%f, &
                              domain%blk( domain%bc(ib)%b ), domain%bc(ib), domain%bcw(a), .false., Tw, q_in )
      twall(lrec(ib)) = Tw
    enddo
    !$omp end do
  end subroutine Wall_States


  !> The conduction remap's guard of its table reads at the walls: a wall face (301-307) of this rank whose T_w the
  !> properties table cannot evaluate (Remap_Table_T_Inside) carries the cell's own temperature instead, the rule
  !> before the wall's own state, so co_H is never called outside the table; one notice, printed once by each
  !> process. One thread (an omp single, after
  !> Wall_States' barrier); the wall cell's slope keeps the ghost 2 T_w - T (module header).
  subroutine Wall_Table_Fallback ( domain )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer  :: ii, ib
    real(R8) :: Tw

    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      if ( domain%bc(ib)%type < 301 .or. domain%bc(ib)%type > 307 ) cycle
      Tw = twall(lrec(ib))
      if ( Remap_Table_T_Inside ( Tw ) ) cycle
      twall(lrec(ib)) = domain%blk( domain%bc(ib)%b )%T( domain%bc(ib)%i, domain%bc(ib)%j, domain%bc(ib)%k )
      if ( .not. table_note ) write(*,'(A,I0,A,I0,A,ES12.4,A)') ' [NOTICE] conduction remap: the wall of bc.txt '// &
        'record ', domain%bc(ib)%rec, ' (type ', domain%bc(ib)%type, ') is at T_w = ', Tw, ' K, outside the '// &
        'properties table: its face carries the cell''s own temperature (printed once by each process)'
      table_note = .true.
    enddo
  end subroutine Wall_Table_Fallback


  !> A temperature the properties table can evaluate (co_H reads the rows int(T) and int(T) + 1): T >= Tmin and
  !> T < Tmax, the rule of the initial field's check and of Check_And_Fix_State; false for a NaN.
  logical function Remap_Table_T_Inside ( T )
    use FUSS_Config_Types_m, only: obj_table
    implicit none
    real(R8), intent(in) :: T
    Remap_Table_T_Inside = T >= real( obj_table%Tmin, R8 ) .and. T < real( obj_table%Tmax, R8 )
  end function Remap_Table_T_Inside


  !> The limited change of a field across the middle cell of three (van Leer), in the volume coordinate along the grid
  !> line: the differences per unit volume between the centres ((v_m + v_c)/2 and (v_c + v_p)/2 apart), times v_c;
  !> 0 at an extremum; clipped so that the value at either face of the middle cell stays between the middle and that
  !> neighbour (|s|/2 <= both differences; inactive on a field linear in the volume coordinate). Swapping the two
  !> neighbours gives exactly -s,
  !> so the two blocks of a connection compute one slope for one cell, to round-off: the values are the same, but
  !> across the connection one block takes the cell's old volume from the block, the other from its ghost cell.
  !> Order: second order in the max norm where the field is monotone along the line or something diffuses it; at a
  !> smooth extremum of a field nothing diffuses the slope is 0 as at any extremum, so the remap is of first order in
  !> the max norm there and of second order in the mean. The limiter itself is Slope_Limiter's; the clip acts on a
  !> slope that is not 0 only, so the limiter's 0 is returned as it is.
  pure function Recon_Slope ( qm, qc, qp, vm, vc, vp ) result ( s )
    real(R8), intent(in) :: qm, qc, qp, vm, vc, vp
    real(R8) :: s, a, b
    a = ( qc - qm ) / ( 0.5d0 * ( vm + vc ) ) * vc
    b = ( qp - qc ) / ( 0.5d0 * ( vc + vp ) ) * vc
    s = Slope_Limiter ( a, b )
    if ( s /= 0.0d0 ) s = sign( min( abs(s), 2.0d0 * abs(qp - qc), 2.0d0 * abs(qc - qm) ), s )
  end function Recon_Slope


  !> The slope limiter of Recon_Slope, the one place the limiter is chosen. From the two one-sided changes a and b of
  !> the middle cell (each a difference per unit volume between the centres, times v_c) it returns van Leer's slope:
  !> the harmonic mean 2 a b / (a + b) where a b > 0 (the same sign), 0 otherwise (an extremum or a flat side).
  !> Recon_Slope forms a and b and clips a result that is not 0. A NaN one-sided change gives 0 (a b > 0 is false), as
  !> the body before the hook did, so a NaN neighbour leaves no trace in the face value: a NaN in a real cell still
  !> stops the run (Check_And_Fix_State; the pyrolysis remap's block audit), and a wall's ghost is NaN only with a NaN
  !> T_w, which the conduction remap's guard reports (Remap_Table_T_Inside).
  pure function Slope_Limiter ( a, b ) result ( s )
    real(R8), intent(in) :: a, b
    real(R8) :: s
    s = 0.0d0
    if ( a * b > 0.0d0 ) s = 2.0d0 * a * b / ( a + b )
  end function Slope_Limiter


  !> T, matID and old volume of the cell m steps (|m| <= 2) from cell (i, j, k) along direction d in block b: a cell of
  !> the block, or the ghost cell of layer g beyond a block face, with the T and matID the ghost fill left there (a
  !> connection 101/201: the other block's cell; a wall 301-307: 2 T_w - T; any other face: the mirrored cell) and as
  !> volume the start geometry's ghost volume of a connection (the ghost cell of vol_old, which Update_Mesh keeps
  !> before the move) or the mirrored cell's old volume.
  subroutine Line_T ( domain, b, i, j, k, d, m, T, mat, v )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer,  intent(in)  :: b, i, j, k, d, m
    real(R8), intent(out) :: T, mat, v
    integer :: c(3), cm(3), g, ib, dm(3)

    dm   = domain%blk(b)%dim
    c    = [ i, j, k ]
    c(d) = c(d) + m
    T    = domain%blk(b)%T(c(1), c(2), c(3))
    mat  = domain%blk(b)%matID(c(1), c(2), c(3))
    if ( c(d) >= 1 .and. c(d) <= dm(d) ) then
      v = domain%blk(b)%vol_old(c(1), c(2), c(3))
      return
    endif
    cm = [ i, j, k ]
    if ( c(d) < 1 ) then
      g     = 1 - c(d)
      cm(d) = 1
      ib    = Face_Record ( b, dm, cm(1), cm(2), cm(3), d, -1 )
      cm(d) = min( g, dm(d) )
    else
      g     = c(d) - dm(d)
      cm(d) = dm(d)
      ib    = Face_Record ( b, dm, cm(1), cm(2), cm(3), d, +1 )
      cm(d) = max( dm(d) - g + 1, 1 )
    endif
    v = domain%blk(b)%vol_old(cm(1), cm(2), cm(3))
    if ( ib > 0 ) then
      if ( domain%bc(ib)%type == 101 ) v = domain%blk(b)%vol_old(c(1), c(2), c(3))
    endif
  end subroutine Line_T

end module FUSS_Mod_ALE_Remap
