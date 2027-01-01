module FUSS_Mod_Allocate_Data
  use FUSS_Mod_MPI, only: fuss_abort
  use, intrinsic :: iso_fortran_env, only : iostat_end
  
  implicit none
  private
  public :: Setup_Block_Geometry, Setup_Data_Structure, Setup_Cell_State, Allocate_Block, deallocate_remote_computation_data
  public :: Root_Reads_IC

contains

  !> Does rank 0 alone read the initial field (one grid level on several ranks)? It then gives every rank the
  !> dimensions and the nodes of every block (Setup_Block_Geometry) and each rank the values of the blocks it holds
  !> (Setup_Data_Structure). With multigrid every rank reads the files: the coarse levels are built from every fine
  !> block on every rank.
  logical function Root_Reads_IC ()
    use FUSS_Config_Types_m, only: obj_multigrid
    use FUSS_Mod_MPI,        only: mpi_size_
    implicit none
    Root_Reads_IC = ( obj_multigrid%MGL == 1 .and. mpi_size_ > 1 )
  end function Root_Reads_IC


  !> The blocks and their nodes, on every rank, from the initial field: before the boundary conditions and the
  !> partition, which read the dimensions and the nodes only (one grid level; with multigrid Setup_Data_Structure
  !> builds them with the other arrays, before the partition). When rank 0 alone read the field (Root_Reads_IC), it
  !> broadcasts the number of blocks, their dimensions and, block by block, their nodes.
  subroutine Setup_Block_Geometry ( domain, IOfield )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: mpi_is_root, mpi_bcast_integer, mpi_bcast_integer_array, mpi_bcast_real_array, message_count
    use Lib_ORION_data
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    type(ORION_data), intent(inout)       :: IOfield
    ! Local
    integer :: b, d, nb, n
    logical :: share, have
    integer, allocatable  :: dims(:,:)
    real(R8), allocatable :: mesh(:,:,:,:)

    share = Root_Reads_IC()
    have  = mpi_is_root .or. .not. share
    nb = 0
    if ( have ) nb = size ( IOfield%block )
    if ( share ) call mpi_bcast_integer ( nb )
    allocate ( dims(3, nb) )
    dims = 0
    if ( have ) then
      do b = 1, nb
        dims(:,b) = [ IOfield%block(b)%Ni, IOfield%block(b)%Nj, IOfield%block(b)%Nk ]
      enddo
    endif
    if ( share .and. nb > 0 ) call mpi_bcast_integer_array ( dims, 3 * nb )
    call Allocate_Blocks ( domain, dims )
    do b = 1, domain%nb
      allocate( domain%blk(b)%node( 0:dims(1,b), 0:dims(2,b), 0:dims(3,b) ) )
      domain%blk(b)%node = FUSS_vector_3D_type( [0.0_R8, 0.0_R8, 0.0_R8] )
      n = 0
      if ( share ) n = message_count ( [3, dims(:,b) + 1], 'the nodes', b )
      if ( have ) then
        if ( share ) call mpi_bcast_real_array ( IOfield%block(b)%mesh, n )
        do d = 1, 3
          domain%blk(b)%node(0:dims(1,b),0:dims(2,b),0:dims(3,b))%c(d) = IOfield%block(b)%mesh(d,0:,0:,0:)
        enddo
      else
        ! the nodes of block b from rank 0, through a block-sized buffer
        allocate ( mesh(3, 0:dims(1,b), 0:dims(2,b), 0:dims(3,b)) )
        call mpi_bcast_real_array ( mesh, n )
        do d = 1, 3
          domain%blk(b)%node(0:dims(1,b),0:dims(2,b),0:dims(3,b))%c(d) = mesh(d,0:,0:,0:)
        enddo
        deallocate ( mesh )
      endif
    enddo

  end subroutine Setup_Block_Geometry


  !> domain%blk(1:nb) and the ijk dimensions of each block, dims(:, b) (Ni, Nj, Nk of the initial field).
  subroutine Allocate_Blocks ( domain, dims )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer, intent(in)                   :: dims(:,:)
    ! Local
    integer :: b, nblocks

    nblocks = size ( dims, 2 )
    allocate( domain%blk( 1:nblocks ) )
    domain%nb = nblocks
    do b = 1, nblocks
      domain%blk(b)%dim(1) = dims(1,b)
      domain%blk(b)%dim(2) = dims(2,b)
      domain%blk(b)%dim(3) = dims(3,b)
    enddo

  end subroutine Allocate_Blocks


  !> The arrays of the blocks and the initial state copied from IOfield. A block of this rank gets every array; a
  !> block of another rank (after the partition, one grid level) only what this rank reads of it (Allocate_Remote_
  !> Block). Before the partition (multigrid) every block is this rank's, and the blocks and their nodes are built
  !> here, as Setup_Block_Geometry builds them otherwise. The Darcy and pyrolysis state of the cells follows the checks
  !> of the copied state (Setup_Cell_State).
  subroutine Setup_Data_Structure ( domain, IOfield )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_io, obj_pyrolysis, obj_darcy
    use FUSS_Global_m
    use FUSS_Mod_MPI,        only: is_local_block, mpi_is_root, mpi_size_, block_owner, mpi_bcast_integer, &
                                   mpi_send_to_rank, mpi_recv_from_root, message_count
    use FUSS_Mod_GhostExchange, only: connection_source_boxes
    use Lib_ORION_data
    
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    type(ORION_data), intent(inout)       :: IOfield
    ! Local
    integer :: b, d, r, nblocks, nv
    logical :: nodes_read, share
    logical, allocatable :: keep_T(:), keep_gam(:), keep_dir(:), donor_of(:,:)
    integer, allocatable :: blo(:,:), bhi(:,:)
   
    nodes_read = allocated ( domain%blk )
    if ( .not. nodes_read ) call Allocate_Blocks ( domain, &
      reshape( [( IOfield%block(b)%Ni, IOfield%block(b)%Nj, IOfield%block(b)%Nk, b = 1, size(IOfield%block) )], &
               [3, size(IOfield%block)] ) )
    nblocks = domain%nb
    if ( any( [( .not. is_local_block(b), b = 1, nblocks )] ) ) then
      call Remote_Keep_Masks ( domain, keep_T, keep_gam, keep_dir )
      allocate( blo(3, nblocks), bhi(3, nblocks) )
      call connection_source_boxes ( domain, blo, bhi )
    endif

    ! Rank 0 alone read the field (Root_Reads_IC): it sends each block's values to the block's rank, and T and matID
    ! of a chimera donor to each rank that keeps them (Donor_Mask), block by block in increasing order; a rank
    ! receives them into IOfield%block(b)%vars, which the copies below read and which is freed after them
    share = nodes_read .and. Root_Reads_IC()
    nv = 0
    if ( share ) then
      if ( mpi_is_root .and. nblocks > 0 ) nv = size ( IOfield%block(1)%vars, 1 )
      call mpi_bcast_integer ( nv )
      if ( mpi_is_root ) then
        allocate ( donor_of(nblocks, mpi_size_ - 1) )
        do r = 1, mpi_size_ - 1
          call Donor_Mask ( domain, r, donor_of(:,r) )
        enddo
      else
        if ( allocated(IOfield%block) ) deallocate ( IOfield%block )
        allocate ( IOfield%block(nblocks) )
        do b = 1, nblocks
          IOfield%block(b)%Ni = domain%blk(b)%dim(1)
          IOfield%block(b)%Nj = domain%blk(b)%dim(2)
          IOfield%block(b)%Nk = domain%blk(b)%dim(3)
        enddo
      endif
    endif
    
    ! IOfield holds T, matID and qvol in every block, and the pyrolysis and Darcy slots when enabled (Read_vtk_tec
    ! allocates 3 + nchi + ndar variables and stops on an initial condition with fewer than two)

    do b = 1, nblocks

      if ( share ) call Scatter_Values ( b )

      if ( .not. is_local_block(b) ) then
        call Allocate_Remote_Block ( domain, b, keep_T(b), keep_gam(b), keep_dir(b), blo(:,b), bhi(:,b), IOfield )
        if ( share ) call Free_Values ( b )
        cycle
      endif

      ! Allocate domain block
      call Allocate_Block ( domain%blk(b), domain%blk(b)%dim )
      
      ! Import domain-block nodes from orion-field
      if ( .not. nodes_read ) then
        do d = 1, 3
          domain%blk(b)%node(0:IOfield%block(b)%Ni,0:IOfield%block(b)%Nj,0:IOfield%block(b)%Nk)%c(d) &
          = IOfield%block(b)%mesh(d,0:,0:,0:)
        enddo
      endif
      ! Import domain-block primitives from orion-field variables
      domain%blk(b)%T(1:IOfield%block(b)%Ni,1:IOfield%block(b)%Nj,1:IOfield%block(b)%Nk) &
      = IOfield%block(b)%vars(1, 1:,1:,1:)
      domain%blk(b)%matID(1:IOfield%block(b)%Ni,1:IOfield%block(b)%Nj,1:IOfield%block(b)%Nk) &
      = IOfield%block(b)%vars(2, 1:,1:,1:)
      domain%blk(b)%qvol(1:IOfield%block(b)%Ni,1:IOfield%block(b)%Nj,1:IOfield%block(b)%Nk) &
      = IOfield%block(b)%vars(3, 1:,1:,1:)
      ! Pyrolysis state: vars(4:3+nsub) as Read_vtk_tec left them
      if ( obj_pyrolysis%enabled ) then
        do r = 1, obj_pyrolysis%nsub
          domain%blk(b)%chi(r,1:IOfield%block(b)%Ni,1:IOfield%block(b)%Nj,1:IOfield%block(b)%Nk) &
          = IOfield%block(b)%vars(3+r, 1:,1:,1:)
        enddo
      endif
      ! Darcy state, as Read_vtk_tec left it: vars(4+nsub)
      ! p_pg (p-init on a new run), vars(5+nsub) T_prev (T when the file
      ! carries none), vars(6+nsub) eta_prev and vars(7+nsub) eta_st (negative
      ! sentinels when absent: Darcy_Init_Cells takes the equation of state).
      if ( obj_darcy%enabled ) then
        domain%blk(b)%p_pg(1:IOfield%block(b)%Ni,1:IOfield%block(b)%Nj,1:IOfield%block(b)%Nk) &
        = IOfield%block(b)%vars(4+obj_pyrolysis%nsub, 1:,1:,1:)
        domain%blk(b)%T_prev(1:IOfield%block(b)%Ni,1:IOfield%block(b)%Nj,1:IOfield%block(b)%Nk) &
        = IOfield%block(b)%vars(5+obj_pyrolysis%nsub, 1:,1:,1:)
        domain%blk(b)%eta_prev(1:IOfield%block(b)%Ni,1:IOfield%block(b)%Nj,1:IOfield%block(b)%Nk) &
        = IOfield%block(b)%vars(6+obj_pyrolysis%nsub, 1:,1:,1:)
        domain%blk(b)%eta_st(1:IOfield%block(b)%Ni,1:IOfield%block(b)%Nj,1:IOfield%block(b)%Nk) &
        = IOfield%block(b)%vars(7+obj_pyrolysis%nsub, 1:,1:,1:)
        ! time-scheme = tr-bdf2: vars(8..10+nsub) p_prev, eta_st_prev, dt_prev (-1 = none: Darcy_Init_Cells)
        if ( obj_darcy%trbdf2 ) then
          domain%blk(b)%p_prev(1:IOfield%block(b)%Ni,1:IOfield%block(b)%Nj,1:IOfield%block(b)%Nk) &
          = IOfield%block(b)%vars(8+obj_pyrolysis%nsub, 1:,1:,1:)
          domain%blk(b)%eta_st_prev(1:IOfield%block(b)%Ni,1:IOfield%block(b)%Nj,1:IOfield%block(b)%Nk) &
          = IOfield%block(b)%vars(9+obj_pyrolysis%nsub, 1:,1:,1:)
          domain%blk(b)%dt_prev(1:IOfield%block(b)%Ni,1:IOfield%block(b)%Nj,1:IOfield%block(b)%Nk) &
          = IOfield%block(b)%vars(10+obj_pyrolysis%nsub, 1:,1:,1:)
        endif
      endif
      if ( share ) call Free_Values ( b )

    enddo
    ! a rank other than 0 holds no block of IOfield (Setup_Output_Solution, the writers: rank 0's)
    if ( share .and. .not. mpi_is_root ) then
      deallocate ( IOfield%block )
      allocate ( IOfield%block(0) )
    endif
    domain%time = obj_io%IOtime

  contains

    !> Block b's values from rank 0: rank 0 sends the block's variables to its rank and T, matID to each rank that keeps
    !> them as a chimera donor; that rank receives them into IOfield%block(b)%vars (nv or 2 variables)
    subroutine Scatter_Values ( b )
      integer, intent(in) :: b
      integer :: ni, nj, nk, q
      real(R8), allocatable :: tm(:,:,:,:)

      ni = domain%blk(b)%dim(1) ; nj = domain%blk(b)%dim(2) ; nk = domain%blk(b)%dim(3)
      ! the counts from the factors (message_count): a product of default integers wraps for a block of about 1.6e8 cells
      if ( mpi_is_root ) then
        do q = 1, mpi_size_ - 1
          if ( block_owner(b) == q ) then
            call mpi_send_to_rank ( IOfield%block(b)%vars, message_count( [nv, ni, nj, nk], 'the initial field', b ), q )
          else if ( donor_of(b, q) ) then
            if ( .not. allocated(tm) ) then
              allocate ( tm(2, ni, nj, nk) )
              tm = IOfield%block(b)%vars(1:2, 1:ni, 1:nj, 1:nk)
            endif
            call mpi_send_to_rank ( tm, message_count( [2, ni, nj, nk], 'the initial field', b ), q )
          endif
        enddo
      else if ( is_local_block(b) ) then
        allocate ( IOfield%block(b)%vars(nv, ni, nj, nk) )
        call mpi_recv_from_root ( IOfield%block(b)%vars, message_count( [nv, ni, nj, nk], 'the initial field', b ) )
      else if ( keep_T(b) ) then
        allocate ( IOfield%block(b)%vars(2, ni, nj, nk) )
        call mpi_recv_from_root ( IOfield%block(b)%vars, message_count( [2, ni, nj, nk], 'the initial field', b ) )
      endif

    end subroutine Scatter_Values

    !> The received values of block b, once copied (a rank other than 0)
    subroutine Free_Values ( b )
      integer, intent(in) :: b
      if ( mpi_is_root ) return
      if ( allocated(IOfield%block(b)%vars) ) deallocate ( IOfield%block(b)%vars )
    end subroutine Free_Values

  end subroutine Setup_Data_Structure


  !> The Darcy and pyrolysis state of the cells of this rank's blocks, from the initial state Setup_Data_Structure
  !> copied. Both take each cell's matID as an index of the material tables and read the pyrolysis tables at its T: the
  !> caller runs them after the checks of the initial field (Check_IC_Values, Check_State in Wrap_Setup), which refuse,
  !> on every rank together, a matID that is not finite or not a material and, under pyrolysis, a T outside the Newton
  !> bracket of the cell's material.
  subroutine Setup_Cell_State ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_pyrolysis, obj_darcy
    use FUSS_Mod_Pyrolysis,  only: Pyrolysis_Init_Cells
    use FUSS_Mod_Darcy,      only: Darcy_Init_Cells
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain

    ! Darcy state of the initial field: the equation-of-state coefficient, the stored gas and the history. BEFORE the
    ! pyrolysis caches, whose field-list round trip (T -> E -> T) reads the stored gas.
    if ( obj_darcy%enabled ) call Darcy_Init_Cells ( domain )
    ! Property caches from (T, chi) and the field-list round-trip self-check
    if ( obj_pyrolysis%enabled ) call Pyrolysis_Init_Cells ( domain )

  end subroutine Setup_Cell_State


  !> A block of another rank, after the partition: what this rank reads of it, as deallocate_remote_computation_data
  !> leaves it (the nodes exist already, Setup_Block_Geometry): T and matID of a chimera donor of a receiver of this
  !> rank (and its face metrics, unwritten), the bounding box of the source cells of its gam_pg (Darcy), the box of
  !> the face metrics of its 306 faces (nodeshift), the node displacements (nodeshift).
  subroutine Allocate_Remote_Block ( domain, b, keep_T, keep_gam, keep_dir, blo, bhi, IOfield )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m,    only: obj_mesh_motion, obj_darcy
    use FUSS_Global_m
    use Lib_ORION_data
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer, intent(in)                   :: b
    logical, intent(in)                   :: keep_T, keep_gam, keep_dir
    integer, intent(in)                   :: blo(3), bhi(3)   ! the box of the source cells (connection_source_boxes)
    type(ORION_data), intent(in)          :: IOfield
    ! Local
    integer :: ni, nj, nk, i, j, k

    ni = domain%blk(b)%dim(1) ; nj = domain%blk(b)%dim(2) ; nk = domain%blk(b)%dim(3)
    if ( obj_mesh_motion%enabled .and. trim(obj_mesh_motion%law) == 'nodeshift' ) then
      allocate( domain%blk(b)%node_disp( 0:ni, 0:nj, 0:nk ) )
      do k = 0, nk ; do j = 0, nj ; do i = 0, ni
        domain%blk(b)%node_disp(i,j,k)%c = 0.0_R8
      enddo ; enddo ; enddo
    endif
    if ( keep_T ) then
      allocate( domain%blk(b)%T( 1-gc:ni+gc, 1-gc:nj+gc, 1-gc:nk+gc ) )
      allocate( domain%blk(b)%matID, mold = domain%blk(b)%T )
      domain%blk(b)%T     = 0.0_R8
      domain%blk(b)%matID = 0.0_R8
      domain%blk(b)%T(1:ni,1:nj,1:nk)     = IOfield%block(b)%vars(1, 1:,1:,1:)
      domain%blk(b)%matID(1:ni,1:nj,1:nk) = IOfield%block(b)%vars(2, 1:,1:,1:)
      allocate( domain%blk(b)%dir(1)%f (0:ni, nj, nk) )
      allocate( domain%blk(b)%dir(2)%f (ni, 0:nj, nk) )
      allocate( domain%blk(b)%dir(3)%f (ni, nj, 0:nk) )
    else if ( keep_dir ) then
      call Keep_306_Dir_Boxes ( domain, b )
    endif
    if ( keep_gam .and. obj_darcy%enabled ) then
      allocate( domain%blk(b)%gam_pg( 9, blo(1):bhi(1), blo(2):bhi(2), blo(3):bhi(3) ) )
      domain%blk(b)%gam_pg = 0.0_R8
    endif

  end subroutine Allocate_Remote_Block


  subroutine Allocate_Block( blk, nijk )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_irs, obj_mesh_motion
    use FUSS_Global_m
    use FUSS_Field_List_m,   only: Field_List_Count, Field_List_Get, field_entry_t
    implicit none
    integer, intent(in)                  :: nijk(3)
    type(FUSS_block_type), intent(inout) :: blk
    ! Local
    integer :: ni, nj, nk, fl, i, j, k
    type(field_entry_t) :: e
    logical :: new_node

    ni = nijk(1) ; nj = nijk(2) ; nk = nijk(3)

    ! Metrics (the nodes: unless Setup_Block_Geometry read them)
    new_node = .not. allocated( blk % node )
    if ( new_node ) allocate( blk % node ( 0:ni, 0:nj, 0:nk ) )

    ! The ALE bookkeeping (previous-step volumes, swept volumes), needed only by
    ! a moving mesh. Allocated on demand so a static run carries no extra memory.
    ! The previous-step node positions are MORPH's (Morph_Update), not a block's.
    if ( obj_mesh_motion%enabled ) then
      allocate( blk % vol_old  ( 1-gc:ni+gc, 1-gc:nj+gc, 1-gc:nk+gc ) )
      allocate( blk % dV_swept ( 6, 1:ni, 1:nj, 1:nk ) )
      blk % vol_old  = 0.0_R8
      blk % dV_swept = 0.0_R8
      ! law = nodeshift: the per-step displacement of
      ! the receding face's nodes, every incarnation of a shared node alike
      if ( trim(obj_mesh_motion%law) == 'nodeshift' ) then
        allocate( blk % node_disp ( 0:ni, 0:nj, 0:nk ) )
        do k = 0, nk ; do j = 0, nj ; do i = 0, ni
          blk % node_disp(i,j,k) % c = 0.0_R8
        enddo ; enddo ; enddo
      endif
    endif

    allocate( blk % M    ( 1-gc:ni+gc, 1-gc:nj+gc, 1-gc:nk+gc ) )
    allocate( blk % dl   ( 1-gc:ni+gc, 1-gc:nj+gc, 1-gc:nk+gc ) )
    allocate( blk % vol  ( 1-gc:ni+gc, 1-gc:nj+gc, 1-gc:nk+gc ) )
    allocate( blk % dir(1) % f (0:ni, nj, nk) )
    allocate( blk % dir(2) % f (ni, 0:nj, nk) )
    allocate( blk % dir(3) % f (ni, nj, 0:nk) )

    ! Prim and Residuals
    allocate( blk % T ( 1-gc:ni+gc, 1-gc:nj+gc, 1-gc:nk+gc ) )
    allocate( blk % TO, blk % R,  blk % matID, blk % qvol, mold = blk % T )

    ! Dt cell center with no ghost cells
    allocate( blk % dtlocal ( 1:ni, 1:nj, 1:nk) )

    ! Temp storage for residuals in IRS
    if ( obj_irs%enabled ) then
      allocate( blk % RS1, blk % RS2, mold = blk % R )
    end if

    ! ------------------------------------------------------------------------
    ! Initialise everything.
    !
    ! Setup_Metrics fills only the INTERIOR cells 1..n of vol/M/dl (ghost-cell
    ! metric is stored separately in bcv%Mg1), so the ghost entries of
    ! these arrays were previously left as whatever the allocator handed back.
    ! That was observable: adding fields to this derived type -- which shifts the
    ! heap layout and therefore the garbage -- changed the results of 254 of 262
    ! solution artefacts across the test suite, including single-grid cases.
    !
    ! Results must not depend on the memory layout of a derived type. Zeroing
    ! here makes runs reproducible across unrelated code changes, which is also
    ! what makes byte-comparison regression gates meaningful at all.
    ! ------------------------------------------------------------------------
    blk % vol   = 0.0_R8
    blk % dl    = FUSS_vector_3D_type( [0.0_R8, 0.0_R8, 0.0_R8] )
    blk % M     = FUSS_tensor_3D_type( reshape([0.0_R8,0.0_R8,0.0_R8, &
                                                0.0_R8,0.0_R8,0.0_R8, &
                                                0.0_R8,0.0_R8,0.0_R8], [3,3]) )
    if ( new_node ) blk % node  = FUSS_vector_3D_type( [0.0_R8, 0.0_R8, 0.0_R8] )

    blk % T       = 0.0_R8
    blk % TO      = 0.0_R8
    blk % R       = 0.0_R8
    blk % matID   = 0.0_R8
    blk % qvol    = 0.0_R8
    blk % dtlocal = 0.0_R8
    if ( obj_irs%enabled ) then
      blk % RS1 = 0.0_R8
      blk % RS2 = 0.0_R8
    end if

    ! Fields of the list: allocated and zeroed here,
    ! freed in deallocate_remote_computation_data, written by IO_Solution. A
    ! managed name without a handler stops the run, so a row added without its
    ! handler fails loudly instead of silently staying unallocated.
    do fl = 1, Field_List_Count()
      e = Field_List_Get( fl )
      if ( .not. e%managed ) cycle
      select case ( trim(e%name) )
        case ('chi')
          allocate( blk % chi ( e%ncomp, 1-gc:ni+gc, 1-gc:nj+gc, 1-gc:nk+gc ) )
          blk % chi = 0.0_R8
        case ('chiO')
          allocate( blk % chiO ( e%ncomp, 1:ni, 1:nj, 1:nk ) )
          blk % chiO = 0.0_R8
        case ('dchi')
          allocate( blk % dchi ( e%ncomp, 1:ni, 1:nj, 1:nk ) )
          blk % dchi = 0.0_R8
        case ('rho_s')
          allocate( blk % rho_s ( 1:ni, 1:nj, 1:nk ) )
          blk % rho_s = 0.0_R8
        case ('k_s')
          allocate( blk % k_s ( 1:ni, 1:nj, 1:nk ) )
          blk % k_s = 0.0_R8
        case ('cp_s')
          allocate( blk % cp_s ( 1:ni, 1:nj, 1:nk ) )
          blk % cp_s = 0.0_R8
        case ('mdot_pg')
          allocate( blk % mdot_pg ( 1:ni, 1:nj, 1:nk ) )
          blk % mdot_pg = 0.0_R8
        ! Darcy closure
        case ('p_pg')
          allocate( blk % p_pg ( 1-gc:ni+gc, 1-gc:nj+gc, 1-gc:nk+gc ) )
          blk % p_pg = 0.0_R8
        case ('p_pgO')
          allocate( blk % p_pgO ( 1:ni, 1:nj, 1:nk ) )
          blk % p_pgO = 0.0_R8
        case ('u_pg')
          allocate( blk % u_pg ( e%ncomp, 1:ni, 1:nj, 1:nk ) )
          blk % u_pg = 0.0_R8
        case ('p_new')
          allocate( blk % p_new ( 1:ni, 1:nj, 1:nk ) )
          blk % p_new = 0.0_R8
        case ('eta_pg')
          allocate( blk % eta_pg ( 1:ni, 1:nj, 1:nk ) )
          blk % eta_pg = 0.0_R8
        case ('eta_prev')
          allocate( blk % eta_prev ( 1:ni, 1:nj, 1:nk ) )
          blk % eta_prev = 0.0_R8
        case ('eta_st')
          allocate( blk % eta_st ( 1:ni, 1:nj, 1:nk ) )
          blk % eta_st = 0.0_R8
        case ('eta_stO')
          allocate( blk % eta_stO ( 1:ni, 1:nj, 1:nk ) )
          blk % eta_stO = 0.0_R8
        case ('gam_pg')
          allocate( blk % gam_pg ( e%ncomp, 1:ni, 1:nj, 1:nk ) )
          blk % gam_pg = 0.0_R8
        case ('pi_pg')
          allocate( blk % pi_pg ( 1:ni, 1:nj, 1:nk ) )
          blk % pi_pg = 0.0_R8
        case ('T_prev')
          allocate( blk % T_prev ( 1:ni, 1:nj, 1:nk ) )
          blk % T_prev = 0.0_R8
        ! time-scheme = tr-bdf2: -1 = no history yet (Darcy_Init_Cells; dt_prev: Solve_Pressure_TR)
        case ('p_prev')
          allocate( blk % p_prev ( 1:ni, 1:nj, 1:nk ) )
          blk % p_prev = -1.0_R8
        case ('eta_st_prev')
          allocate( blk % eta_st_prev ( 1:ni, 1:nj, 1:nk ) )
          blk % eta_st_prev = -1.0_R8
        case ('dt_prev')
          allocate( blk % dt_prev ( 1:ni, 1:nj, 1:nk ) )
          blk % dt_prev = -1.0_R8
        case default
          write(*,'(A)') ' [ERROR] Allocate_Block: no handler for the managed field '//trim(e%name)
          call fuss_abort ( 1 )
      end select
    enddo

  end subroutine Allocate_Block
  

  !> Which blocks of other ranks this rank keeps arrays of (every rank, after the partition and the boundary
  !> conditions): keep_T the chimera donors of its receivers, keep_gam the source blocks of its connections under the
  !> Darcy closure, keep_dir the 306 owners under nodeshift.
  subroutine Remote_Keep_Masks ( domain, needs_remote_T, needs_remote_gam, needs_remote_dir )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_mesh_motion
    use FUSS_Mod_MPI, only: is_local_block, mpi_rank_
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    logical, allocatable, intent(out) :: needs_remote_T(:), needs_remote_gam(:), needs_remote_dir(:)
    integer :: i

    ! Build mask of remote blocks whose T and matID (and dir) must be kept:
    !  - chimera (102): remote donors of a receiver block this rank owns.
    !    Ghost_Chimera reads both: T (refreshed by the chimera exchange) and
    !    matID (static, as loaded from the initial condition).
    !    Not 104: its donors are cells of the other solver.
    allocate(needs_remote_T(domain%nb))
    call Donor_Mask ( domain, mpi_rank_, needs_remote_T )

    ! Under the Darcy closure, the remote source block of a connection
    ! into a block this rank owns keeps its gam_pg over the bounding box of the source
    ! cells: the connection rows read the neighbour's Gamma there, which Exchange_Gam_Halo
    ! refreshes
    allocate(needs_remote_gam(domain%nb))
    needs_remote_gam = .false.
    do i = 1, domain%nbound
      if (domain%bc(i)%type /= 101) cycle
      if (is_local_block(domain%bc(i)%b) .and. .not. is_local_block(domain%bc(i)%bs)) &
        needs_remote_gam(domain%bc(i)%bs) = .true.
    end do

    ! A receding ablating wall (law = nodeshift): a remote block owning 306
    ! faces keeps its face metrics, where Allgather_306_State puts each face's current area
    ! and normal every step for the nodal recession rates
    allocate(needs_remote_dir(domain%nb))
    needs_remote_dir = .false.
    if (trim(obj_mesh_motion%law) == 'nodeshift') then
      do i = 1, domain%nbound
        if (domain%bc(i)%type == 306) needs_remote_dir(domain%bc(i)%b) = .true.
      end do
    end if

  end subroutine Remote_Keep_Masks


  !> The chimera donors of rank r that are blocks of another rank: the donor blocks of the receiver records (102) of
  !> r's blocks (Remote_Keep_Masks, r = this rank). The records and the owners are the same on every rank, so every rank
  !> computes the same mask for a given r: rank 0 sends each rank the donors it keeps (Setup_Data_Structure).
  subroutine Donor_Mask ( domain, r, mask )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: block_owner
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer, intent(in)                :: r
    logical, intent(out)               :: mask(:)
    integer :: b, i, c

    mask = .false.
    do i = 1, domain%nbound
      if (domain%bc(i)%type /= 102) cycle
      if (.not. allocated(domain%bch(domain%bc(i)%aux)%donorID)) cycle
      if (.not. Owns(domain%bc(i)%b)) cycle
      do c = 1, size(domain%bch(domain%bc(i)%aux)%donorID, 1)
        b = domain%bch(domain%bc(i)%aux)%donorID(c, 1)
        if (b < 1 .or. b > domain%nb) cycle
        if (.not. Owns(b)) mask(b) = .true.
      end do
    end do

  contains

    !> Is block x rank r's (every block is, before the partition: is_local_block for r)
    logical function Owns ( x )
      integer, intent(in) :: x
      Owns = .true.
      if (allocated(block_owner)) Owns = ( block_owner(x) == r )
    end function Owns

  end subroutine Donor_Mask


  !> The face metrics of a 306 owner of another rank under nodeshift: per direction, the bounding box of its 306 faces,
  !> zeroed, where Allgather_306_State writes each face's area and normal before the nodal averages read them; a
  !> direction without 306 faces freed.
  subroutine Keep_306_Dir_Boxes ( domain, b )
    use FUSS_Advanced_Types_m
    use FUSS_Lib_BC_Fluxes, only: Face_Index
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer, intent(in) :: b
    integer :: i, d, fi(3), flo(3, 3), fhi(3, 3)
    type(FUSS_f_metrics_type), allocatable :: fbox(:,:,:)

    flo = huge(1); fhi = -huge(1)
    do i = 1, domain%nbound
      if (domain%bc(i)%type /= 306) cycle
      if (domain%bc(i)%b /= b) cycle
      call Face_Index(domain%bc(i)%f, d, domain%bc(i)%i, domain%bc(i)%j, domain%bc(i)%k, fi(1), fi(2), fi(3))
      flo(:,d) = min(flo(:,d), fi)
      fhi(:,d) = max(fhi(:,d), fi)
    end do
    do d = 1, 3
      if (any(fhi(:,d) < flo(:,d))) then
        if (allocated(domain%blk(b)%dir(d)%f)) deallocate(domain%blk(b)%dir(d)%f)
      else
        allocate(fbox(flo(1,d):fhi(1,d), flo(2,d):fhi(2,d), flo(3,d):fhi(3,d)))
        fbox = FUSS_f_metrics_type( [0.0_R8, 0.0_R8, 0.0_R8], 0.0_R8 )
        call move_alloc(fbox, domain%blk(b)%dir(d)%f)
      end if
    end do

  end subroutine Keep_306_Dir_Boxes


  subroutine deallocate_remote_computation_data(domain)
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: is_local_block
    use FUSS_Mod_GhostExchange, only: connection_source_boxes
    use FUSS_Field_List_m, only: Field_List_Count, Field_List_Get, field_entry_t

    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer :: b, d, fl
    integer :: blo(3, domain%nb), bhi(3, domain%nb)
    type(field_entry_t) :: e
    logical, allocatable :: needs_remote_T(:), needs_remote_gam(:), needs_remote_dir(:)
    real(R8), allocatable :: gbox(:,:,:,:)

    call Remote_Keep_Masks ( domain, needs_remote_T, needs_remote_gam, needs_remote_dir )
    call connection_source_boxes(domain, blo, bhi)

    do b = 1, domain%nb
      if (is_local_block(b)) cycle

      ! Computation arrays — free on all ranks
      if (allocated(domain%blk(b)%TO))           deallocate(domain%blk(b)%TO)
      if (allocated(domain%blk(b)%R))            deallocate(domain%blk(b)%R)
      if (allocated(domain%blk(b)%fas_f))        deallocate(domain%blk(b)%fas_f)
      if (allocated(domain%blk(b)%fas_h0))       deallocate(domain%blk(b)%fas_h0)
      if (allocated(domain%blk(b)%RS1))          deallocate(domain%blk(b)%RS1)
      if (allocated(domain%blk(b)%RS2))          deallocate(domain%blk(b)%RS2)
      if (allocated(domain%blk(b)%dtlocal))      deallocate(domain%blk(b)%dtlocal)
      if (allocated(domain%blk(b)%qvol))         deallocate(domain%blk(b)%qvol)

      ! Fields of the list, same policy as TO/R
      do fl = 1, Field_List_Count()
        e = Field_List_Get( fl )
        if ( .not. e%managed ) cycle
        select case ( trim(e%name) )
          case ('chi')    ; if (allocated(domain%blk(b)%chi))     deallocate(domain%blk(b)%chi)
          case ('chiO')   ; if (allocated(domain%blk(b)%chiO))    deallocate(domain%blk(b)%chiO)
          case ('dchi')   ; if (allocated(domain%blk(b)%dchi))    deallocate(domain%blk(b)%dchi)
          case ('rho_s')  ; if (allocated(domain%blk(b)%rho_s))   deallocate(domain%blk(b)%rho_s)
          case ('k_s')    ; if (allocated(domain%blk(b)%k_s))     deallocate(domain%blk(b)%k_s)
          case ('cp_s')   ; if (allocated(domain%blk(b)%cp_s))    deallocate(domain%blk(b)%cp_s)
          case ('mdot_pg'); if (allocated(domain%blk(b)%mdot_pg)) deallocate(domain%blk(b)%mdot_pg)
          case ('p_pg')   ; if (allocated(domain%blk(b)%p_pg))    deallocate(domain%blk(b)%p_pg)
          case ('p_pgO')  ; if (allocated(domain%blk(b)%p_pgO))   deallocate(domain%blk(b)%p_pgO)
          case ('u_pg')   ; if (allocated(domain%blk(b)%u_pg))    deallocate(domain%blk(b)%u_pg)
          case ('p_new')  ; if (allocated(domain%blk(b)%p_new))   deallocate(domain%blk(b)%p_new)
          case ('eta_pg') ; if (allocated(domain%blk(b)%eta_pg))  deallocate(domain%blk(b)%eta_pg)
          case ('eta_prev'); if (allocated(domain%blk(b)%eta_prev)) deallocate(domain%blk(b)%eta_prev)
          case ('eta_st') ; if (allocated(domain%blk(b)%eta_st))  deallocate(domain%blk(b)%eta_st)
          case ('eta_stO'); if (allocated(domain%blk(b)%eta_stO)) deallocate(domain%blk(b)%eta_stO)
          case ('gam_pg')
            if (allocated(domain%blk(b)%gam_pg)) then
              if (needs_remote_gam(b)) then
                ! the box of the source cells, with the values it holds (indices of the block)
                allocate(gbox(size(domain%blk(b)%gam_pg, 1), blo(1,b):bhi(1,b), blo(2,b):bhi(2,b), blo(3,b):bhi(3,b)))
                gbox = domain%blk(b)%gam_pg(:, blo(1,b):bhi(1,b), blo(2,b):bhi(2,b), blo(3,b):bhi(3,b))
                call move_alloc(gbox, domain%blk(b)%gam_pg)
              else
                deallocate(domain%blk(b)%gam_pg)
              end if
            end if
          case ('pi_pg')  ; if (allocated(domain%blk(b)%pi_pg))   deallocate(domain%blk(b)%pi_pg)
          case ('T_prev') ; if (allocated(domain%blk(b)%T_prev))  deallocate(domain%blk(b)%T_prev)
          case ('p_prev') ; if (allocated(domain%blk(b)%p_prev))  deallocate(domain%blk(b)%p_prev)
          case ('eta_st_prev'); if (allocated(domain%blk(b)%eta_st_prev)) deallocate(domain%blk(b)%eta_st_prev)
          case ('dt_prev'); if (allocated(domain%blk(b)%dt_prev)) deallocate(domain%blk(b)%dt_prev)
          case default
            write(*,'(A)') ' [ERROR] deallocate_remote_computation_data: no handler for the managed field '//trim(e%name)
            call fuss_abort ( 1 )
        end select
      enddo

      ! T and matID — free unless this remote block is a chimera donor
      if (.not. needs_remote_T(b)) then
        if (allocated(domain%blk(b)%T))     deallocate(domain%blk(b)%T)
        if (allocated(domain%blk(b)%matID)) deallocate(domain%blk(b)%matID)
      end if

      ! The motion history of a moving mesh: only a block's own rank moves it and
      ! remaps its cells
      if (allocated(domain%blk(b)%vol_old))  deallocate(domain%blk(b)%vol_old)
      if (allocated(domain%blk(b)%dV_swept)) deallocate(domain%blk(b)%dV_swept)

      ! Metrics of a block of another rank: freed on every rank, root included (root's wall output reads only the
      ! nodes, and every reader of M, dl, vol walks the rank's own blocks). Keep dir on blocks needed for
      ! manifold (BC_Manifold reads blk(Bs)%dir%f%A)
      ! The nodes stay on every rank: a block connection between
      ! two ranks builds its ghost metric from the neighbour's node planes, which
      ! exchange_node_planes refreshes each step, and root gathers them for output.
      if (allocated(domain%blk(b)%M))    deallocate(domain%blk(b)%M)
      if (allocated(domain%blk(b)%dl))   deallocate(domain%blk(b)%dl)
      if (allocated(domain%blk(b)%vol))  deallocate(domain%blk(b)%vol)
      if (.not. needs_remote_T(b) .and. .not. needs_remote_dir(b)) then
        do d = 1, 3
          if (allocated(domain%blk(b)%dir(d)%f)) deallocate(domain%blk(b)%dir(d)%f)
        end do
      else if (.not. needs_remote_T(b)) then
        call Keep_306_Dir_Boxes ( domain, b )
      end if
    end do

    deallocate(needs_remote_T, needs_remote_gam, needs_remote_dir)

  end subroutine deallocate_remote_computation_data


end module FUSS_Mod_Allocate_Data