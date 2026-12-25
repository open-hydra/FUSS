!>@brief The ONLY file in FUSS that names both FUSS and MORPH types.
!>
!> MORPH is a standalone geometry component (lib/MORPH) that must never
!> depend on FUSS, so that extracting it into its own hydra solver is a
!> directory move rather than a rewrite. This adapter is the seam.
!> Keeping it to one file is checked mechanically by test/run_morph_guards.sh.
!>
!> WHY THERE IS A COPY HERE
!> ------------------------
!> Giving MORPH structurally identical types was assumed to make the
!> adapter a copy-free pass-through. It does not: Fortran treats structurally
!> identical derived types as DISTINCT types, so a FUSS_vector_3D_type array
!> cannot be passed to a morph_vec3_t dummy. The options were to alias the
!> storage with c_f_pointer, or to copy. This copies, because:
!>
!>   * it is obviously correct, with no aliasing or contiguity assumptions;
!>   * it is O(nodes) per call, the same order as the metric computation it
!>     feeds, so it cannot be worse than a constant factor;
!>   * profiling the per-step metric refresh comes before
!>     optimising it, and this is part of that same measurement.
!>
!> If profiling later shows the copy matters, the fix is local to this file
!> (alias via c_f_pointer) and changes no interface.
!>
!> BIT-IDENTITY
!> ------------
!> Only cells 1..dim are copied back, which is exactly the range the original
!> Setup_Metrics filled -- the ghost entries of blk%M / blk%dl / blk%vol were
!> never written by it (the metric of the first ghost cell lives separately in bcv%Mg1).
!> Leaving them untouched is what lets the zero-motion regression reproduce the
!> Phase 0 results bit-identically.
module FUSS_Adapter_Morph
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use FUSS_Base_Types_m
  use FUSS_Advanced_Types_m
  use Morph_API

  implicit none
  private

  public :: Adapter_Mesh_Type
  public :: Adapter_Block_Metrics
  public :: Adapter_Update_Mesh
  public :: Adapter_Free

  !> One geometry bundle per block, kept across calls so the per-step path does
  !> not churn the allocator. Indexed by block number.
  type(morph_geom_t), allocatable, save :: geom_(:)

  !> Motion laws. One PRESCRIBED instance per block, because that law caches the
  !> reference mesh it displaces from; a single shared instance would apply
  !> block 1's reference geometry to every block. The static and translation
  !> laws are stateless so one instance of each suffices.
  type(morph_motion_static_t),                  save :: law_static_
  type(morph_motion_translation_t),             save :: law_trans_
  type(morph_motion_prescribed_t), allocatable, save :: law_pre_(:)
  !> nodeshift: one instance per block, holding that
  !> block's receding face and this step's displacement of its nodes.
  type(morph_motion_nodeshift_t),  allocatable, save :: law_shift_(:)

contains

  !> Classify the mesh (1-D / 2-D / 2-D-axisymmetric / 3-D) using block 1.
  !> Returns what FUSS's globals `ndir` and `delthe` used to be set to directly.
  subroutine Adapter_Mesh_Type ( blk, ndir_out, delthe_out )
    type(FUSS_block_type), intent(in)  :: blk
    integer(I4),           intent(out) :: ndir_out
    real(R8),              intent(out) :: delthe_out
    ! Local
    type(morph_vec3_t), allocatable :: node(:,:,:)

    call pack_nodes ( blk, node )
    call Morph_Mesh_Type ( node, blk%dim, ndir_out, delthe_out )

  end subroutine Adapter_Mesh_Type


  !> Compute cell volume, metric tensor, cell lengths, face normals and areas
  !> for one block, writing them into the block's own arrays.
  subroutine Adapter_Block_Metrics ( blk, nb, b, ok, message, ci, cj, ck )
    use FUSS_Config_Types_m, only: obj_mesh_motion
    type(FUSS_block_type), intent(inout) :: blk
    integer(I4),           intent(in)    :: nb        !> number of blocks
    integer(I4),           intent(in)    :: b         !> this block's index
    logical,               intent(out)   :: ok
    character(len=*),      intent(out)   :: message
    integer(I4),           intent(out)   :: ci, cj, ck
    ! Local
    type(morph_vec3_t), allocatable :: node(:,:,:)
    type(morph_status_t) :: status
    type(morph_geom_t)   :: unset        !> a bundle never set up: no array allocated, every scalar at its default
    integer(I4) :: i, j, k, d

    if ( .not. allocated(geom_) ) allocate( geom_(1:nb) )

    call pack_nodes ( blk, node )
    call Morph_Metrics_Block_Wrapper ( node, blk%dim, geom_(b), status )

    ok = status%ok()
    message = status%message
    ci = status%i; cj = status%j; ck = status%k

    ! ---- Copy back, interior cells only (see the header note on bit-identity).
    do k = 1, blk%dim(3)
    do j = 1, blk%dim(2)
    do i = 1, blk%dim(1)
      blk%vol(i,j,k)   = geom_(b)%vol(i,j,k)
      blk%M(i,j,k)%c   = geom_(b)%M(i,j,k)%c
      blk%dl(i,j,k)%c  = geom_(b)%dl(i,j,k)%c
    enddo; enddo; enddo

    ! Face normals and areas. Bounds match FUSS's allocation exactly:
    !   dir(1)%f(0:ni, nj, nk)  dir(2)%f(ni, 0:nj, nk)  dir(3)%f(ni, nj, 0:nk)
    do d = 1, 3
      do k = lbound(blk%dir(d)%f,3), ubound(blk%dir(d)%f,3)
      do j = lbound(blk%dir(d)%f,2), ubound(blk%dir(d)%f,2)
      do i = lbound(blk%dir(d)%f,1), ubound(blk%dir(d)%f,1)
        blk%dir(d)%f(i,j,k)%N = geom_(b)%dir(d)%f(i,j,k)%n
        blk%dir(d)%f(i,j,k)%A = geom_(b)%dir(d)%f(i,j,k)%A
      enddo; enddo; enddo
    enddo

    ! A static mesh never reads the bundle again: it is freed here, by assigning a bundle never set up. That releases
    ! every allocatable component, whatever the library adds, and resets every scalar of the bundle with it (its cell
    ! counts, its set-up flag, any other the library adds): a reader of such a scalar takes it here, before this line.
    ! The library's update refuses a bundle in that state ("Morph_Update called before Morph_Init"); a second set-up of
    ! the block builds it again. A moving mesh keeps its bundle: it is the motion's state (Adapter_Update_Mesh).
    if ( .not. obj_mesh_motion%enabled ) geom_(b) = unset

  end subroutine Adapter_Block_Metrics


  !> Advance one block's mesh by dt under the configured law and refresh every
  !> geometric quantity the ALE state update needs.
  !>
  !> Returns the relative discrete-GCL residual so the caller can assert on it.
  !> That assertion is the whole safety net for the moving-mesh path: if the
  !> geometry and the state update disagree about how much volume was swept, the
  !> solution is silently wrong rather than obviously broken.
  subroutine Adapter_Update_Mesh ( blk, nb, b, t, dt, gcl_rel, sweep_ratio, si, sj, sk, &
                                   ok, message, ci, cj, ck )
    use FUSS_Config_Types_m, only: obj_mesh_motion
    use FUSS_Mod_Recession,  only: recede_dir, recede_side
    type(FUSS_block_type), intent(inout) :: blk
    integer(I4),           intent(in)    :: nb, b
    real(R8),              intent(in)    :: t, dt
    real(R8),              intent(out)   :: gcl_rel
    real(R8),              intent(out)   :: sweep_ratio      !> max volume swept out / cell volume
    integer(I4),           intent(out)   :: si, sj, sk       !> where that maximum is
    logical,               intent(out)   :: ok
    character(len=*),      intent(out)   :: message
    integer(I4),           intent(out)   :: ci, cj, ck
    ! Local
    type(morph_vec3_t), allocatable :: node(:,:,:), node_old(:,:,:)
    type(morph_status_t) :: status
    integer(I4) :: i, j, k, d, a, c, lo(3), hi(3), sface
    real(R8)    :: gcl_abs

    gcl_rel     = 0.0_R8
    sweep_ratio = 0.0_R8
    si = 0; sj = 0; sk = 0

    if ( .not. allocated(law_pre_) ) then
      allocate( law_pre_(1:nb) )
      do i = 1, nb
        law_pre_(i)%name  = 'prescribed'
        law_pre_(i)%amp   = obj_mesh_motion%amp
        law_pre_(i)%kx    = obj_mesh_motion%kx
        law_pre_(i)%ky    = obj_mesh_motion%ky
        law_pre_(i)%kz    = obj_mesh_motion%kz
        law_pre_(i)%omega = obj_mesh_motion%omega
        law_pre_(i)%taper_to_boundary = obj_mesh_motion%taper
      enddo
      law_trans_%name = 'translation'
      law_trans_%vel  = obj_mesh_motion%vel
      if ( trim(obj_mesh_motion%law) == 'nodeshift' ) then
        allocate( law_shift_(1:nb) )
        do i = 1, nb
          law_shift_(i)%name = 'nodeshift'
          if ( recede_dir(i) == 0 ) cycle
          law_shift_(i)%dir  = recede_dir(i)
          law_shift_(i)%side = recede_side(i)
        enddo
      endif
    endif

    call pack_nodes ( blk, node )
    allocate( node_old, source = node )

    ! Keep the names here in sync with the allowed list in Register_Numerics:
    ! an unlisted name reaching `case default` would run the static law with the
    ! ALE path switched on. Validate_Registry is what makes that unreachable.
    select case ( trim(obj_mesh_motion%law) )
    case ( 'prescribed' )
      call Morph_Update ( node, node_old, blk%dim, t, dt, law_pre_(b), geom_(b), status )
    case ( 'translation' )
      call Morph_Update ( node, node_old, blk%dim, t, dt, law_trans_,  geom_(b), status )
    case ( 'nodeshift' )
      if ( recede_dir(b) > 0 ) then
        ! this step's displacement of the receding face's nodes, computed per
        ! node over every block that shares it (Compute_Node_Recession)
        d = recede_dir(b)
        sface = 0
        if ( recede_side(b) == 2 ) sface = blk%dim(d)
        lo = 0 ; hi = blk%dim
        lo(d) = sface ; hi(d) = sface
        if ( allocated(law_shift_(b)%disp) ) deallocate( law_shift_(b)%disp )
        select case ( d )
          case (1) ; allocate( law_shift_(b)%disp( 0:blk%dim(2), 0:blk%dim(3) ) )
          case (2) ; allocate( law_shift_(b)%disp( 0:blk%dim(1), 0:blk%dim(3) ) )
          case default ; allocate( law_shift_(b)%disp( 0:blk%dim(1), 0:blk%dim(2) ) )
        end select
        do k = lo(3), hi(3) ; do j = lo(2), hi(2) ; do i = lo(1), hi(1)
          select case ( d )
            case (1) ; a = j ; c = k
            case (2) ; a = i ; c = k
            case default ; a = i ; c = j
          end select
          law_shift_(b)%disp(a,c)%c = blk%node_disp(i,j,k)%c
        enddo ; enddo ; enddo
        call Morph_Update ( node, node_old, blk%dim, t, dt, law_shift_(b), geom_(b), status )
      else
        call Morph_Update ( node, node_old, blk%dim, t, dt, law_static_,   geom_(b), status )
      endif
    case default
      call Morph_Update ( node, node_old, blk%dim, t, dt, law_static_,  geom_(b), status )
    end select

    ok = status%ok()
    message = status%message
    ci = status%i; cj = status%j; ck = status%k
    if ( .not. ok ) return

    call Morph_GCL_Residual ( geom_(b), blk%dim, gcl_abs, gcl_rel )
    call Morph_Swept_Outflow_Ratio ( geom_(b), blk%dim, sweep_ratio, si, sj, sk )

    ! ---- Copy the new geometry back into the block's own arrays.
    do k = 0, blk%dim(3)
    do j = 0, blk%dim(2)
    do i = 0, blk%dim(1)
      blk%node(i,j,k)%c     = node(i,j,k)%c
    enddo; enddo; enddo

    do k = 1, blk%dim(3)
    do j = 1, blk%dim(2)
    do i = 1, blk%dim(1)
      blk%vol(i,j,k)          = geom_(b)%vol(i,j,k)
      blk%vol_old(i,j,k)      = geom_(b)%vol_old(i,j,k)
      blk%dV_swept(1:6,i,j,k) = geom_(b)%dV_swept(1:6,i,j,k)
      blk%M(i,j,k)%c          = geom_(b)%M(i,j,k)%c
      blk%dl(i,j,k)%c         = geom_(b)%dl(i,j,k)%c
    enddo; enddo; enddo

    do d = 1, 3
      do k = lbound(blk%dir(d)%f,3), ubound(blk%dir(d)%f,3)
      do j = lbound(blk%dir(d)%f,2), ubound(blk%dir(d)%f,2)
      do i = lbound(blk%dir(d)%f,1), ubound(blk%dir(d)%f,1)
        blk%dir(d)%f(i,j,k)%N = geom_(b)%dir(d)%f(i,j,k)%n
        blk%dir(d)%f(i,j,k)%A = geom_(b)%dir(d)%f(i,j,k)%A
      enddo; enddo; enddo
    enddo

  end subroutine Adapter_Update_Mesh


  subroutine Adapter_Free ()
    if ( allocated(geom_)   ) deallocate( geom_ )
    if ( allocated(law_pre_) ) deallocate( law_pre_ )
    if ( allocated(law_shift_) ) deallocate( law_shift_ )
  end subroutine Adapter_Free


  ! ---------------------------------------------------------------------------

  !> FUSS_vector_3D_type -> morph_vec3_t. See the header for why this copies.
  subroutine pack_nodes ( blk, node )
    type(FUSS_block_type),           intent(in)  :: blk
    type(morph_vec3_t), allocatable, intent(out) :: node(:,:,:)
    ! Local
    integer(I4) :: i, j, k

    allocate( node( 0:blk%dim(1), 0:blk%dim(2), 0:blk%dim(3) ) )

    do k = 0, blk%dim(3)
    do j = 0, blk%dim(2)
    do i = 0, blk%dim(1)
      node(i,j,k)%c = blk%node(i,j,k)%c
    enddo; enddo; enddo

  end subroutine pack_nodes


  !> Thin indirection so the `use` of Morph_Metrics_Block stays inside the
  !> adapter rather than leaking the non-facade module name into FUSS.
  subroutine Morph_Metrics_Block_Wrapper ( node, dim, geom, status )
    use Morph_API, only: Morph_Init
    type(morph_vec3_t),   intent(in)    :: node(0:,0:,0:)
    integer(I4),          intent(in)    :: dim(3)
    type(morph_geom_t),   intent(inout) :: geom
    type(morph_status_t), intent(out)   :: status

    call Morph_Init ( node, dim, geom, status )

  end subroutine Morph_Metrics_Block_Wrapper

end module FUSS_Adapter_Morph
