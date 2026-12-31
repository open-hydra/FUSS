!> Unit check of the exchange of entry values with a selection of receiving blocks (exchange_entry_values with want)
!> and of the source face and the receiving block of a send entry (entry_send_cell). On three ranks: twelve block
!> connections (records) between six blocks, block b on rank mod(b - 1, 3), written by hand into the schedule in the
!> order build_ghost_schedule gives it (each list in record order, grouped by the other rank). want selects the
!> receiving blocks 2, 3 and 6: the rank pairs (1, 0) and (2, 0) then carry no entry, (0, 2) and (1, 2) all of theirs,
!> (0, 1) its first entry only and (2, 1) its second only. Each send entry packs its record's number, its source block
!> and a third value of the record; after the exchange with want every selected recv entry holds the values of its own
!> record and every other one its sentinel; the same exchange without want delivers every entry. On one process (a
!> build without MPI, or one rank) nothing travels: every value keeps its sentinel.
program entry_values_check
  use iso_fortran_env, only: R8 => real64
  use FUSS_Mod_MPI,           only: mpi_rank_, mpi_size_, mpi_init_env, mpi_finalize_env
  use FUSS_Mod_GhostExchange, only: ghost_sched, allocate_exchange_schedules, entry_send_cell, exchange_entry_values, &
                                    TAG_REMAP_W
  implicit none
  integer, parameter :: NR = 12, NB = 6, NV = 3
  ! the records: receiving block, source block
  integer, parameter :: bm(NR) = [ 1, 2, 1, 3, 5, 3, 4, 5, 4, 6, 2, 6 ]
  integer, parameter :: bs(NR) = [ 2, 1, 3, 1, 6, 2, 5, 4, 6, 4, 3, 5 ]
  logical, parameter :: want(NB) = [ .false., .true., .true., .false., .false., .true. ]
  real(R8), allocatable :: sbuf(:,:), rbuf(:,:)
  integer :: nfail, r, e, k, b, i, j, kk, f, rb, nsnd, nrcv, nprocs

  nfail = 0
  call mpi_init_env ()
  nprocs = mpi_size_
  if ( nprocs /= 1 .and. nprocs /= 3 ) then
    print '(A,I0,A)', 'EntryValues: FAIL (', nprocs, ' ranks: the check runs on 1 or 3)'
    error stop 1
  endif
  call allocate_exchange_schedules ( 1 )
  r = mpi_rank_
  call schedule ( r )
  nsnd = ghost_sched%n_send
  nrcv = ghost_sched%n_recv

  ! the source face and the receiving block of every send entry
  do e = 1, nsnd
    call entry_send_cell ( e, b, i, j, kk, f, rb )
    k = ghost_sched%send_list(e)%bc_idx
    if ( b /= bs(k) .or. f /= face_of(k) .or. rb /= bm(k) .or. i /= k ) then
      nfail = nfail + 1
      print '(A,I0,A,I0,A,5(1X,I0))', 'EntryValues: FAIL (rank ', r, ': send entry ', e, &
            ' gives block, cell, face, receiving block', b, i, f, rb, k
    endif
  enddo

  allocate ( sbuf(NV, max(nsnd, 1)), rbuf(NV, max(nrcv, 1)) )
  do e = 1, nsnd
    k = ghost_sched%send_list(e)%bc_idx
    sbuf(:, e) = [ real(k, R8), real(bs(k), R8), real(100 * k + 7, R8) ]
  enddo

  ! with want: the selected entries only
  rbuf = -1.0_R8
  call exchange_entry_values ( NV, sbuf, rbuf, TAG_REMAP_W, want )
  call verify ( .true. )
  ! without want: every entry
  rbuf = -1.0_R8
  call exchange_entry_values ( NV, sbuf, rbuf, TAG_REMAP_W )
  call verify ( .false. )

  if ( nfail == 0 ) then
    print '(A,I0,A,I0,A,I0,A)', 'EntryValues: PASS (rank ', r, ' of ', nprocs, ', ', nrcv, ' recv entries)'
  else
    print '(A,I0,A,I0,A)', 'EntryValues: FAIL (rank ', r, ': ', nfail, ' check(s))'
  endif
  call mpi_finalize_env ()
  if ( nfail /= 0 ) error stop 1

contains

  integer function face_of ( k ) result ( f )
    integer, intent(in) :: k
    f = mod( k, 6 ) + 1
  end function face_of

  !> The schedule of rank me as build_ghost_schedule writes it: a send entry per record whose source block is the
  !> rank's and receiving block another rank's, a recv entry per record the other way, each list in record order
  !> grouped by the other rank (increasing), the groups' offsets and counts. On one process: no entry.
  subroutine schedule ( me )
    integer, intent(in) :: me
    integer :: o, q, n, nsr, nrr
    integer :: owner(NB)
    owner = [ ( mod( b - 1, 3 ), b = 1, NB ) ]
    if ( nprocs == 1 ) then
      ghost_sched%n_send = 0 ; ghost_sched%n_recv = 0
      ghost_sched%n_send_ranks = 0 ; ghost_sched%n_recv_ranks = 0
      allocate ( ghost_sched%send_list(0), ghost_sched%recv_list(0), ghost_sched%send_groups(0), ghost_sched%recv_groups(0) )
      return
    endif
    allocate ( ghost_sched%send_list(count( [ ( owner(bs(k)) == me, k = 1, NR ) ] )) )
    allocate ( ghost_sched%recv_list(count( [ ( owner(bm(k)) == me, k = 1, NR ) ] )) )
    allocate ( ghost_sched%send_groups(2), ghost_sched%recv_groups(2) )
    n = 0 ; nsr = 0
    do q = 0, 2
      if ( q == me ) cycle
      o = n + 1
      do k = 1, NR
        if ( owner(bs(k)) /= me .or. owner(bm(k)) /= q ) cycle
        n = n + 1
        ghost_sched%send_list(n)%bc_idx       = k
        ghost_sched%send_list(n)%local_block  = bs(k)
        ghost_sched%send_list(n)%remote_block = bm(k)
        ghost_sched%send_list(n)%remote_rank  = q
        ghost_sched%send_list(n)%src_i = k ; ghost_sched%send_list(n)%src_j = 1 ; ghost_sched%send_list(n)%src_k = 1
        ghost_sched%send_list(n)%src_f = face_of(k)
        ghost_sched%send_list(n)%dst_i = -1 ; ghost_sched%send_list(n)%dst_j = -1 ; ghost_sched%send_list(n)%dst_k = -1
        ghost_sched%send_list(n)%dst_f = -1
      enddo
      nsr = nsr + 1
      ghost_sched%send_groups(nsr)%rank = q ; ghost_sched%send_groups(nsr)%offset = o
      ghost_sched%send_groups(nsr)%count = n - o + 1
    enddo
    ghost_sched%n_send = n ; ghost_sched%n_send_ranks = nsr
    n = 0 ; nrr = 0
    do q = 0, 2
      if ( q == me ) cycle
      o = n + 1
      do k = 1, NR
        if ( owner(bm(k)) /= me .or. owner(bs(k)) /= q ) cycle
        n = n + 1
        ghost_sched%recv_list(n)%bc_idx       = k
        ghost_sched%recv_list(n)%local_block  = bm(k)
        ghost_sched%recv_list(n)%remote_block = bs(k)
        ghost_sched%recv_list(n)%remote_rank  = q
      enddo
      nrr = nrr + 1
      ghost_sched%recv_groups(nrr)%rank = q ; ghost_sched%recv_groups(nrr)%offset = o
      ghost_sched%recv_groups(nrr)%count = n - o + 1
    enddo
    ghost_sched%n_recv = n ; ghost_sched%n_recv_ranks = nrr
  end subroutine schedule

  !> Every recv entry against its record (selected, or every entry without want) or its sentinel.
  subroutine verify ( with_want )
    logical, intent(in) :: with_want
    real(R8) :: expect(NV)
    do e = 1, nrcv
      k = ghost_sched%recv_list(e)%bc_idx
      expect = [ real(k, R8), real(bs(k), R8), real(100 * k + 7, R8) ]
      if ( nprocs == 1 .or. ( with_want .and. .not. want(bm(k)) ) ) expect = -1.0_R8
      if ( any( rbuf(:, e) /= expect ) ) then
        nfail = nfail + 1
        print '(A,I0,A,L1,A,I0,A,I0,A,3(1X,F0.1))', 'EntryValues: FAIL (rank ', r, ', want ', with_want, &
              ': recv entry ', e, ' of record ', k, ' holds', rbuf(:, e)
      endif
    enddo
  end subroutine verify

end program entry_values_check
