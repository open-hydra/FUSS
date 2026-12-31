!> Unit check of the rows of the partner's gas histories that the pyrolysis remap keeps at the shared faces
!> (Remap_Rows_Setup): one row per shared face (101) of a block of this rank that recedes, none in any other run. On
!> hand-written records over two blocks, block 2 receding (an ablating face) and block 1 not: a run whose mesh does not
!> move, a run without the pressure model, a moving run of one block without a shared face and the two blocks on one
!> rank keep no row and allocate nothing; the two blocks on one rank keep the two rows of block 2's shared faces, and
!> as ranks 0 and 1 of two (block 1 on rank 0, block 2 on rank 1) rank 0 keeps none and rank 1 the two. Then the
!> remap's work arrays on the two blocks (Remap_Setup): qwall a column per wall face, qface a column per wall or shared
!> face (Remap_Columns_Setup), not one per record. In every case the map of the connections to the rows (Remap_Row_Of):
!> each shared face of a receding block a row of its own in 1..n, every other shared face 0. One process.
program remap_rows_check
  use FUSS_Advanced_Types_m, only: FUSS_domain_type
  use FUSS_Config_Types_m,   only: obj_mesh_motion, obj_darcy
  use FUSS_Mod_Recession,    only: recede_dir
  use FUSS_Mod_ALE_Remap,    only: Remap_Rows_Setup, Remap_Row_Count, Remap_Columns_Setup, Remap_Column_Count, &
                                    Remap_Setup, Remap_Row_Of
  implicit none
  ! the records: code and block
  integer, parameter :: NR = 6
  integer, parameter :: code(NR) = [ 306, 101, 101, 101, 101, 300 ]
  integer, parameter :: blk(NR)  = [   2,   2,   1,   2,   1,   1 ]
  type(FUSS_domain_type) :: d
  integer :: nfail, nwall, ncol, ntwall, nqwall, nqface

  nfail = 0
  allocate ( recede_dir(2) ) ; recede_dir = [ 0, 1 ]

  ! the mesh does not move
  call records ( [ 1, 2, 3, 4, 5, 6 ] )
  obj_mesh_motion%enabled = .false. ; obj_darcy%enabled = .true.
  call expect ( 'a run whose mesh does not move', 0, .false. )
  ! gas-closure type 1 (no pressure model)
  obj_mesh_motion%enabled = .true. ; obj_darcy%enabled = .false.
  call expect ( 'a run without the pressure model', 0, .false. )
  ! one moving block without a shared face (its ablating face and a symmetry face)
  obj_darcy%enabled = .true.
  call records ( [ 1 ] )
  d%bc(1)%type = 306 ; d%bc(1)%b = 2
  call expect ( 'one moving block without a shared face', 0, .false. )
  ! the two blocks on one rank, also under tr-bdf2
  call records ( [ 1, 2, 3, 4, 5, 6 ] )
  call expect ( 'two blocks, block 2 receding', 2, .true. )
  obj_darcy%trbdf2 = .true.
  call expect ( 'two blocks, block 2 receding, tr-bdf2', 2, .true. )
  obj_darcy%trbdf2 = .false.
  ! as the ranks of two: block 1 on rank 0, block 2 on rank 1
  call records ( [ 3, 5, 6 ] )
  call expect ( 'rank 0 of two, block 1 only', 0, .false. )
  call records ( [ 1, 2, 4 ] )
  call expect ( 'rank 1 of two, block 2 only', 2, .true. )
  ! the work arrays on both blocks of one rank: one wall face (306) and four shared faces of six records
  call records ( [ 1, 2, 3, 4, 5, 6 ] )
  allocate ( d%blk(2) ) ; d%blk(1)%dim = [ 2, 2, 1 ] ; d%blk(2)%dim = [ 2, 2, 1 ]
  call Remap_Columns_Setup ( d )
  call Remap_Setup ( d, 5, 5, 5 )
  call Remap_Column_Count ( nwall, ncol, ntwall, nqwall, nqface )
  if ( nqwall /= 1 .or. nqface /= 5 ) then
    nfail = nfail + 1
    print '(A,2(1X,I0),A)', 'RemapRows: FAIL (the work arrays: qwall and qface columns', nqwall, nqface, &
          '; expected 1 5)'
  endif

  if ( nfail == 0 ) then
    print '(A)', 'RemapRows: PASS'
  else
    print '(A,I0,A)', 'RemapRows: FAIL (', nfail, ' check(s))'
    error stop 1
  endif

contains

  !> The records of the list, those of idx being this rank's (local_bc_idx), in the order of the list; the rank's
  !> connections numbered in its table of connections (bcc, the row bc%aux) in that order.
  subroutine records ( idx )
    integer, intent(in) :: idx(:)
    integer :: r, nc
    if ( allocated(d%bc) ) deallocate ( d%bc )
    if ( allocated(d%bcc) ) deallocate ( d%bcc )
    if ( allocated(d%local_bc_idx) ) deallocate ( d%local_bc_idx )
    d%nb = 2
    d%nbound = NR
    allocate ( d%bc(NR) )
    nc = 0
    do r = 1, NR
      d%bc(r)%type = code(r) ; d%bc(r)%b = blk(r)
      if ( code(r) == 101 .and. any( idx == r ) ) then   ! the connections of the rank, each with its row in bcc
        nc = nc + 1 ; d%bc(r)%aux = nc
      endif
    enddo
    allocate ( d%bcc(nc) )
    d%n_local_bc = size(idx)
    allocate ( d%local_bc_idx(size(idx)) )
    d%local_bc_idx = idx
  end subroutine records

  subroutine expect ( what, n0, alloc0 )
    character(len=*), intent(in) :: what
    integer,          intent(in) :: n0
    logical,          intent(in) :: alloc0
    integer :: n, ii, ib, r
    logical :: allocd, seen(8), ok
    call Remap_Rows_Setup ( d )
    call Remap_Row_Count ( n, allocd )
    if ( n /= n0 .or. ( allocd .neqv. alloc0 ) ) then
      nfail = nfail + 1
      print '(A,A,A,I0,A,L1,A,I0,A,L1,A)', 'RemapRows: FAIL (', what, ': ', n, ' rows, allocated ', allocd, &
            '; expected ', n0, ', ', alloc0, ')'
    endif
    ! the map: a row of its own in 1..n0 for each shared face of a receding block, 0 for every other shared face
    seen = .false.
    do ii = 1, d%n_local_bc
      ib = d%local_bc_idx(ii)
      if ( d%bc(ib)%type /= 101 ) cycle
      r = Remap_Row_Of ( d%bc(ib)%aux )
      if ( n0 > 0 .and. recede_dir(d%bc(ib)%b) > 0 ) then
        ok = r >= 1 .and. r <= min( n0, size(seen) )
        if ( ok ) ok = .not. seen(r)
        if ( ok ) seen(r) = .true.
      else
        ok = r == 0
      endif
      if ( .not. ok ) then
        nfail = nfail + 1
        print '(A,A,A,I0,A,I0,A,I0,A)', 'RemapRows: FAIL (', what, ': record ', ib, ' has row ', r, &
              '; expected a row of its own in 1..', n0, ' for a shared face of a receding block, else 0)'
      endif
    enddo
  end subroutine expect

end program remap_rows_check
