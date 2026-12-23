!> Unit check of the geometry bundle of a static block (Adapter_Morph.f90): once Adapter_Block_Metrics has copied the
!> metrics into the block, a static mesh frees the block's bundle; the update entry then refuses the block with the
!> library's message, and does not read the freed arrays; a second set-up builds the bundle again. Checks, on one block
!> of 2 x 2 x 1 cells (cells of 0.5 x 0.5 x 0.1), with the static law:
!>   1. Adapter_Block_Metrics succeeds, and every cell's volume is 0.5 x 0.5 x 0.1 within 4 ulps;
!>   2. Adapter_Update_Mesh on the block then returns ok = .false. with the message "Morph_Update called before
!>      Morph_Init" (a bundle not set up);
!>   3. Adapter_Block_Metrics again succeeds and gives the volumes of check 1, bit for bit.
!> A bundle that stays set up after the copy-back, or that is set up again with zero cells, fails check 2: the update
!> then succeeds. The block holds the arrays of a moving mesh that the update writes back (vol_old, dV_swept), so that
!> such an update ends on check 2 and not in a write to an array never allocated.
program morph_bundle_check
  use iso_fortran_env,       only: R8 => real64
  use FUSS_Advanced_Types_m, only: FUSS_block_type
  use FUSS_Config_Types_m,   only: obj_mesh_motion
  use FUSS_Adapter_Morph,    only: Adapter_Block_Metrics, Adapter_Update_Mesh
  implicit none
  integer, parameter    :: ni = 2, nj = 2, nk = 1
  real(R8), parameter   :: v0 = 0.5_R8 * 0.5_R8 * 0.1_R8
  type(FUSS_block_type) :: blk
  real(R8), allocatable :: vol1(:,:,:)
  real(R8)              :: gcl_rel, sweep_ratio
  character(len=256)    :: message
  logical               :: ok
  integer               :: i, j, k, ci, cj, ck, si, sj, sk, nfail

  obj_mesh_motion%law = 'static'
  obj_mesh_motion%enabled = .false.
  nfail = 0

  blk%dim = [ ni, nj, nk ]
  allocate ( blk%node(0:ni, 0:nj, 0:nk), blk%vol(ni, nj, nk), blk%M(ni, nj, nk), blk%dl(ni, nj, nk) )
  allocate ( blk%dir(1)%f(0:ni, nj, nk), blk%dir(2)%f(ni, 0:nj, nk), blk%dir(3)%f(ni, nj, 0:nk) )
  ! The arrays a moving block carries: an update that runs on a bundle still set up writes them back.
  allocate ( blk%vol_old(ni, nj, nk), blk%dV_swept(6, ni, nj, nk) )
  do k = 0, nk; do j = 0, nj; do i = 0, ni
    blk%node(i,j,k)%c = [ 0.5_R8 * i, 0.5_R8 * j, 0.1_R8 * k ]
  enddo; enddo; enddo

  ! 1. the set-up
  call Adapter_Block_Metrics ( blk, 1, 1, ok, message, ci, cj, ck )
  if ( .not. ok ) then
    write(*,'(A)') ' check 1: Adapter_Block_Metrics failed: '//trim(message)
    nfail = nfail + 1
  else if ( any( abs(blk%vol - v0) > 4.0_R8 * spacing(v0) ) ) then
    write(*,'(A,ES24.16)') ' check 1: a cell volume differs from 0.5 x 0.5 x 0.1: ', maxval(abs(blk%vol - v0))
    nfail = nfail + 1
  endif
  vol1 = blk%vol

  ! 2. the update on the freed bundle
  call Adapter_Update_Mesh ( blk, 1, 1, 0.0_R8, 1.0e-3_R8, gcl_rel, sweep_ratio, si, sj, sk, ok, message, ci, cj, ck )
  if ( ok ) then
    write(*,'(A)') ' check 2: Adapter_Update_Mesh succeeded on a block whose bundle was freed'
    nfail = nfail + 1
  else if ( index(message, 'Morph_Update called before Morph_Init') == 0 ) then
    write(*,'(A)') ' check 2: Adapter_Update_Mesh refused the block with another message: '//trim(message)
    nfail = nfail + 1
  endif

  ! 3. a second set-up
  call Adapter_Block_Metrics ( blk, 1, 1, ok, message, ci, cj, ck )
  if ( .not. ok ) then
    write(*,'(A)') ' check 3: the second Adapter_Block_Metrics failed: '//trim(message)
    nfail = nfail + 1
  else if ( any( blk%vol /= vol1 ) ) then
    write(*,'(A)') ' check 3: the second set-up gives other volumes'
    nfail = nfail + 1
  endif

  if ( nfail == 0 ) then
    write(*,'(A)') 'MorphBundle: PASS (the freed bundle of a static block is refused by the update, built again by a set-up)'
  else
    write(*,'(A,I0,A)') 'MorphBundle: FAILED (', nfail, ' checks)'
    error stop 1
  endif
end program morph_bundle_check
