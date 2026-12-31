!> Unit check of the columns of the remaps' per-face work arrays (Remap_Columns_Setup): one per wall face (301-307) of
!> this rank's blocks, then one per shared face (101), none for any other record; the wall temperatures hold the wall
!> columns only. On hand-written records over two blocks (walls 301, 302, 306, shared faces, a null record, a symmetry
!> face, a coupled face) as one rank holding both blocks, as the rank of block 2 alone, and as a rank whose records are
!> neither walls nor shared faces. Then the face maps of the two blocks (Remap_Common_Setup): one per block face that
!> holds a record, none for the other faces (here 8 of the 12). Last, the conduction remap's test of a wall temperature
!> against the properties table (Remap_Table_T_Inside): T >= Tmin and T < Tmax, false for a NaN. One process.
program remap_columns_check
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  use iso_fortran_env,       only: R8 => real64
  use FUSS_Advanced_Types_m, only: FUSS_domain_type
  use FUSS_Config_Types_m,   only: obj_table
  use FUSS_Mod_ALE_Remap,    only: Remap_Columns_Setup, Remap_Column_Count, Remap_Common_Setup, Remap_Map_Count, &
                                   Remap_Table_T_Inside
  implicit none
  ! the records: code, block, face and cell (two blocks of 2 x 2 x 1 cells)
  integer, parameter :: NR = 8
  integer, parameter :: code(NR) = [ 301, 101, 0, 306, 101, 300, 302, 103 ]
  integer, parameter :: blk(NR)  = [   1,   1, 1,   2,   2,   2,   1,   2 ]
  integer, parameter :: face(NR) = [   3,   2, 5,   4,   1,   3,   1,   2 ]
  integer, parameter :: ci(NR)   = [   1,   2, 1,   1,   1,   1,   1,   2 ]
  integer, parameter :: cj(NR)   = [   1,   1, 1,   2,   1,   1,   1,   1 ]
  type(FUSS_domain_type) :: d
  integer :: nfail, nmap

  nfail = 0
  call records ( [ 1, 2, 3, 4, 5, 6, 7, 8 ] )
  call expect ( 'both blocks on one rank', 3, 5, 3 )
  call records ( [ 4, 5, 6, 8 ] )
  call expect ( 'the rank of block 2', 1, 2, 1 )
  call records ( [ 3, 6, 8 ] )
  call expect ( 'a rank without walls or shared faces', 0, 0, 1 )

  ! the face maps of both blocks on one rank: block 1 has records on its faces 1, 2, 3 and 5, block 2 on 1, 2, 3 and 4
  call records ( [ 1, 2, 3, 4, 5, 6, 7, 8 ] )
  allocate ( d%blk(2) ) ; d%blk(1)%dim = [ 2, 2, 1 ] ; d%blk(2)%dim = [ 2, 2, 1 ]
  call Remap_Common_Setup ( d )
  call Remap_Map_Count ( nmap )
  if ( nmap /= 8 ) then
    nfail = nfail + 1
    print '(A,I0,A)', 'RemapColumns: FAIL (the face maps: ', nmap, '; expected 8, one per block face with a record)'
  endif

  ! the conduction remap's test of a wall temperature against a table of the rows 200 to 400 K: inside on [200, 400)
  obj_table%Tmin = 200 ; obj_table%Tmax = 400
  call inside ( 200.0d0, .true., 'the first row' )
  call inside ( nearest ( 400.0d0, -1.0d0 ), .true., 'the largest value below the last row' )
  call inside ( 400.0d0, .false., 'the last row' )
  call inside ( nearest ( 200.0d0, -1.0d0 ), .false., 'the largest value below the first row' )
  call inside ( 401.5d0, .false., 'a value past the last row' )
  call inside ( ieee_value ( 0.0_R8, ieee_quiet_nan ), .false., 'a NaN' )
  call inside ( ieee_value ( 0.0_R8, ieee_positive_inf ), .false., '+infinity' )

  if ( nfail == 0 ) then
    print '(A)', 'RemapColumns: PASS'
  else
    print '(A,I0,A)', 'RemapColumns: FAIL (', nfail, ' check(s))'
    error stop 1
  endif

contains

  !> The records of the list, those of idx being this rank's (local_bc_idx), in the order of the list.
  subroutine records ( idx )
    integer, intent(in) :: idx(:)
    integer :: r
    if ( allocated(d%bc) ) deallocate ( d%bc )
    if ( allocated(d%local_bc_idx) ) deallocate ( d%local_bc_idx )
    d%nb = 2
    d%nbound = NR
    allocate ( d%bc(NR) )
    do r = 1, NR
      d%bc(r)%type = code(r) ; d%bc(r)%b = blk(r) ; d%bc(r)%f = face(r)
      d%bc(r)%i = ci(r) ; d%bc(r)%j = cj(r) ; d%bc(r)%k = 1
    enddo
    d%n_local_bc = size(idx)
    allocate ( d%local_bc_idx(size(idx)) )
    d%local_bc_idx = idx
  end subroutine records

  subroutine expect ( what, nwall0, ncol0, ntwall0 )
    character(len=*), intent(in) :: what
    integer,          intent(in) :: nwall0, ncol0, ntwall0
    integer :: nwall, ncol, ntwall
    call Remap_Columns_Setup ( d )
    call Remap_Column_Count ( nwall, ncol, ntwall )
    if ( nwall /= nwall0 .or. ncol /= ncol0 .or. ntwall /= ntwall0 ) then
      nfail = nfail + 1
      print '(A,A,A,3(1X,I0),A,3(1X,I0),A)', 'RemapColumns: FAIL (', what, ': walls, columns, wall temperatures', &
            nwall, ncol, ntwall, '; expected', nwall0, ncol0, ntwall0, ')'
    endif
  end subroutine expect

  !> One case of Remap_Table_T_Inside: T and the expected answer.
  subroutine inside ( T, want, what )
    real(R8),         intent(in) :: T
    logical,          intent(in) :: want
    character(len=*), intent(in) :: what
    if ( Remap_Table_T_Inside ( T ) .neqv. want ) then
      nfail = nfail + 1
      print '(A,A,A,L1,A)', 'RemapColumns: FAIL (a wall temperature against the table, ', what, ': expected ', want, ')'
    endif
  end subroutine inside

end program remap_columns_check
