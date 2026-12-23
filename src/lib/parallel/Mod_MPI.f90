!>@brief MPI infrastructure module for FUSS.
!> Provides MPI environment management, block partitioning, and
!> global reduction wrappers. When compiled without USE_MPI, all
!> routines are no-ops or identity operations (serial fallback).
module FUSS_Mod_MPI
#ifdef USE_MPI
  use mpi
#endif
  use iso_fortran_env, only: R8 => real64, I4 => int32, output_unit, error_unit
  !$ use omp_lib, only: omp_get_thread_num

  implicit none
  private

  ! --- Public state ---
  integer, public :: mpi_rank_ = 0        !< This process rank (0 in serial)
  integer, public :: mpi_size_ = 1        !< Total number of MPI processes
  logical, public :: mpi_is_root = .true.  !< True on rank 0

  ! --- Outcome of reading a decomposition map ---
  integer, parameter :: MAP_ABSENT = 0, MAP_READ = 1, MAP_ERROR = 2

  ! --- Block-to-rank mapping ---
  integer, allocatable, public :: block_owner(:)     !< block_owner(b) = rank owning block b
  integer, allocatable, public :: local_block_ids(:) !< Global block IDs owned by this rank
  integer, public :: n_local_blocks = 0

  ! --- Public procedures ---
  public :: mpi_init_env, mpi_finalize_env
  public :: is_local_block
  public :: partition_blocks
  public :: mpi_allreduce_sum_r8, mpi_allreduce_min_r8, mpi_allreduce_max_r8
  public :: mpi_gather_r8
  public :: mpi_allreduce_sum_r8_array
  public :: mpi_reduce_sum_r8, mpi_reduce_sum_r8_array
  public :: mpi_allreduce_norm2
  public :: mpi_bcast_logical, mpi_bcast_integer, mpi_bcast_real, mpi_bcast_chars
  public :: mpi_gather_block_columns
  public :: mpi_allreduce_max_r8_array, mpi_bcast_real_array, mpi_bcast_integer_array
  public :: mpi_send_to_rank, mpi_recv_from_root, message_count
  public :: mpi_gather_block_segments, mpi_allgather_block_segments

  !> Tags of the block gathers below (the table is in Mod_GhostExchange): one
  !> message per block, posted in increasing block order on both sides, so one tag per gather
  !> matches the k-th receive from a rank with the k-th block that rank sends.
  integer, parameter :: TAG_BLOCK_GATHER = 15, TAG_SEGMENT_GATHER = 16
  !> Tag of the values root sends to one rank at set-up (the initial field, block by block): root sends them in
  !> increasing block order and each rank receives them in that order, so the k-th receive of a rank takes the k-th
  !> message root sends it.
  integer, parameter :: TAG_IC_SCATTER = 17
  public :: mpi_abort_all, mpi_stop_all, mpi_stop_if_any, mpi_stop_first, stop_from_thread
  public :: check_mpi_error
  public :: fuss_abort, fuss_abort_in_thread, fuss_abort_check
  public :: mpi_barrier_all

  ! --- Fatal stops ---
  !> The code a worker thread recorded in an OpenMP region (fuss_abort_in_thread);
  !> the master stops the run after the region (fuss_abort_check). 0 = none.
  integer :: fuss_abort_code = 0

contains


  !> Initialize MPI environment with thread support. Call early in main program.
  !> Uses MPI_THREAD_FUNNELED: only master thread makes MPI calls.
  subroutine mpi_init_env()
#ifdef USE_MPI
    integer :: ierr, provided
    logical :: already
    
    call MPI_Initialized(already, ierr)
    if (.not. already) then
      call MPI_INIT_THREAD(MPI_THREAD_FUNNELED, provided, ierr)
      call check_mpi_error(ierr)
      if (provided < MPI_THREAD_FUNNELED) then
        write(*,'(A)') ' ERROR: MPI does not support the required threading level (MPI_THREAD_FUNNELED)'
        call flush_output_units()
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
      end if
    end if
    call MPI_COMM_RANK(MPI_COMM_WORLD, mpi_rank_, ierr)
    call check_mpi_error(ierr)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, mpi_size_, ierr)
    call check_mpi_error(ierr)
    mpi_is_root = (mpi_rank_ == 0)
#else
    mpi_rank_ = 0
    mpi_size_ = 1
    mpi_is_root = .true.
#endif
  end subroutine mpi_init_env


  !> Finalize MPI environment. Call at end of main program.
  subroutine mpi_finalize_env()
#ifdef USE_MPI
    integer :: ierr
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)
    call MPI_FINALIZE(ierr)
#endif
  end subroutine mpi_finalize_env


  !> Check if block b is owned by this rank.
  logical function is_local_block(b)
    integer, intent(in) :: b

    if (.not. allocated(block_owner)) then
      is_local_block = .true.  ! Serial mode or not yet partitioned
      return
    end if
    is_local_block = (block_owner(b) == mpi_rank_)
  end function is_local_block


  !> Partition nb blocks across MPI ranks.
  !> blk_ncells(b) = total number of cells in block b; blk_dims(:,b) = its cells
  !> along i, j, k.
  !> When map_file is given (the decomposition map that the key decomposition-map
  !> names), the rank of every block is read from it (read_decomposition_map); a
  !> file that cannot be read, or that does not fit the mesh or the run, stops the
  !> run. Otherwise blocks are walked largest-first (LPT), so the balance depends
  !> only on the cell counts and not on the order the blocks appear in the mesh
  !> file.
  subroutine partition_blocks(nb, blk_ncells, blk_dims, map_file)
    integer, intent(in) :: nb
    integer, intent(in) :: blk_ncells(nb)
    integer, intent(in), optional :: blk_dims(3,nb)
    character(len=*), intent(in), optional :: map_file
    ! Local
    integer :: b, i, j, r, nloc, tmp
    integer, allocatable :: rank_load(:), order(:), map_owner(:)
    logical :: from_map

    if (allocated(block_owner)) deallocate(block_owner)
    if (allocated(rank_load)) deallocate(rank_load)
    allocate(block_owner(nb))
    allocate(rank_load(0:mpi_size_-1))
    allocate(order(nb))
    rank_load = 0

    ! Order blocks by descending cell count (insertion sort: nb is small).
    ! Ties keep mesh order, so the result is reproducible.
    do b = 1, nb
      order(b) = b
    end do
    do i = 2, nb
      tmp = order(i)
      j = i - 1
      do while (j >= 1)
        if (blk_ncells(order(j)) >= blk_ncells(tmp)) exit
        order(j+1) = order(j)
        j = j - 1
      end do
      order(j+1) = tmp
    end do

    ! Greedy: assign each block, largest first, to the rank with the least load
    do i = 1, nb
      b = order(i)
      r = minloc(rank_load, dim=1) - 1   ! rank with minimum load (0-indexed)
      block_owner(b) = r
      rank_load(r) = rank_load(r) + blk_ncells(b)
    end do
    deallocate(order)

    ! The assignment of the decomposition map, when one is named, replaces it
    from_map = .false.
    if (present(blk_dims) .and. present(map_file)) then
      allocate(map_owner(nb))
      call read_decomposition_map(map_file, nb, blk_dims, blk_ncells, map_owner, from_map)
      if (from_map) then
        block_owner = map_owner
        rank_load = 0
        do b = 1, nb
          rank_load(block_owner(b)) = rank_load(block_owner(b)) + blk_ncells(b)
        end do
      end if
      deallocate(map_owner)
    end if

    if (from_map) then
      call report_partition_balance(nb, blk_ncells, rank_load, map_file)
    else
      call report_partition_balance(nb, blk_ncells, rank_load)
    end if

    ! Build local block list
    nloc = count(block_owner == mpi_rank_)
    n_local_blocks = nloc
    if (allocated(local_block_ids)) deallocate(local_block_ids)
    allocate(local_block_ids(nloc))
    nloc = 0
    do b = 1, nb
      if (block_owner(b) == mpi_rank_) then
        nloc = nloc + 1
        local_block_ids(nloc) = b
      end if
    end do

    deallocate(rank_load)
  end subroutine partition_blocks


  !> Balance of the partition, printed by rank 0. With map_file, the assignment
  !> was read from that file: say so, and warn about ranks it leaves without blocks.
  subroutine report_partition_balance(nb, blk_ncells, rank_load, map_file)
    integer, intent(in) :: nb
    integer, intent(in) :: blk_ncells(nb)
    integer, intent(in) :: rank_load(0:)
    character(len=*), intent(in), optional :: map_file
    ! Local
    real(R8) :: ideal, eff

    if (mpi_rank_ /= 0) return
    if (present(map_file) .and. mpi_size_ <= 1) then
      write(*,'(A,A)') '  MPI partition read from ', trim(map_file)
      return
    end if
    if (mpi_size_ <= 1) return

    ideal = real(sum(blk_ncells), R8) / real(mpi_size_, R8)
    eff   = ideal / real(maxval(rank_load), R8) * 100.0_R8

    write(*,'(A,I0,A,I0,A,F5.1,A)') '  FUSS MPI partition: ', nb, ' blocks over ', &
      mpi_size_, ' ranks, balance ', eff, '% of ideal'

    if (present(map_file)) then
      write(*,'(A,A)') '  MPI partition read from ', trim(map_file)
      if (count(rank_load == 0) > 0 .and. mpi_size_ > nb) then
        write(*,'(A,I0,A,I0,A,I0,A)') '  WARNING: the decomposition map gives no block to ', count(rank_load == 0), &
          ' of ', mpi_size_, ' ranks; they idle (the mesh has only ', nb, ' blocks).'
      else if (count(rank_load == 0) > 0) then
        write(*,'(A,I0,A,I0,A)') '  WARNING: the decomposition map gives no block to ', count(rank_load == 0), &
          ' of ', mpi_size_, ' ranks; they idle.'
      else if (real(maxval(blk_ncells), R8) > ideal) then
        write(*,'(A,I0,A)') '  NOTE: balance is capped by the largest block (', &
          maxval(blk_ncells), ' cells); only a finer mesh split can improve it.'
      end if
    else if (mpi_size_ > nb) then
      write(*,'(A,I0,A,I0,A)') '  WARNING: blocks are indivisible - only ', nb, &
        ' of ', mpi_size_, ' ranks have work, the rest idle. Reduce ranks or split the mesh.'
    else if (real(maxval(blk_ncells), R8) > ideal) then
      write(*,'(A,I0,A)') '  NOTE: balance is capped by the largest block (', &
        maxval(blk_ncells), ' cells); only a finer mesh split can improve it.'
    end if
  end subroutine report_partition_balance


  !> Block-to-rank assignment from a decomposition map, the file the ATLAS mesh
  !> decomposer (MDB) writes: lines starting with '#' are comments; then one line
  !> per block, blocks 1 to nb in order, with the 13 integers
  !>   new parent i0 i1 j0 j1 k0 k1 ni nj nk cells rank
  !> of which FUSS uses new (the block), ni nj nk and cells (checked against the
  !> mesh) and rank (from 0). The first '#' line after the block lines ends them
  !> (MDB writes the face origins of the blocks after it). The ranks must lie
  !> between 0 and N-1; when the mesh has at least as many blocks as the run has
  !> ranks, the highest rank must be used too, or the map was written for another
  !> number of ranks, an error; with fewer blocks than ranks, some ranks idle
  !> whatever the map, with a warning (report_partition_balance), as without a
  !> map. A directory in place of the file is an error too.
  !> Rank 0 reads the file and broadcasts what it
  !> found, so that every rank takes the same decision: the assignment in owner
  !> (found true), or an error, which every rank prints before every rank stops
  !> (mpi_stop_all, exit code 1). A file that does not exist is an error: the
  !> map is read only when the key decomposition-map names it.
  subroutine read_decomposition_map(path, nb, blk_dims, blk_ncells, owner, found)
    character(len=*), intent(in) :: path
    integer, intent(in)  :: nb
    integer, intent(in)  :: blk_dims(3,nb), blk_ncells(nb)
    integer, intent(out) :: owner(nb)
    logical, intent(out) :: found
    ! Local
    integer :: status
    character(len=256) :: message
#ifdef USE_MPI
    integer :: ierr
#endif

    owner   = -1
    status  = MAP_ABSENT
    message = ''
    if (mpi_rank_ == 0) call parse_decomposition_map(path, nb, blk_dims, blk_ncells, owner, status, message)
#ifdef USE_MPI
    if (mpi_size_ > 1) then
      call MPI_BCAST(status, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr)
      call MPI_BCAST(owner, nb, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr)
      call MPI_BCAST(message, len(message), MPI_CHARACTER, 0, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr)
    end if
#endif
    if (status == MAP_ERROR) then
      write(*,'(A,I4,A,A)') ' [RANK ', mpi_rank_, '] ERROR: ', trim(message)
      flush(output_unit)
#ifdef USE_MPI
      if (mpi_size_ > 1) call MPI_BARRIER(MPI_COMM_WORLD, ierr)
#endif
      ! Every rank has the error, broadcast by rank 0: the ranks stop together, so that the output of every rank reaches the
      ! log, and not with MPI_ABORT, which only makes a best attempt to stop the processes
      call mpi_stop_all('decomposition map error (see above)')
    end if
    found = (status == MAP_READ)
  end subroutine read_decomposition_map


  !> Internal: read and check the decomposition map on rank 0 (read_decomposition_map).
  subroutine parse_decomposition_map(path, nb, blk_dims, blk_ncells, owner, status, message)
    character(len=*), intent(in)    :: path
    integer, intent(in)             :: nb
    integer, intent(in)             :: blk_dims(3,nb), blk_ncells(nb)
    integer, intent(inout)          :: owner(nb)
    integer, intent(out)            :: status
    character(len=*), intent(inout) :: message
    ! Local
    integer, parameter :: UNSET = -huge(1)
    character(len=1024) :: line
    integer :: unit, ios, nline, nrow, v(13), b
    logical :: exists, is_dir, in_rows

    ! The map is read only when the key decomposition-map names it: a file that does
    ! not exist is an error (it cannot be opened, below), and so is a directory of
    ! that name. gfortran reports a directory as existing (and path/. too); ifx does
    ! not, but opens it.
    status = MAP_ERROR
    inquire(file=path, exist=exists)
    inquire(file=trim(path)//'/.', exist=is_dir)
    if (.not. exists .and. .not. is_dir) then
      open(newunit=unit, file=path, status='old', action='read', iostat=ios)
      if (ios == 0) then
        close(unit)
        is_dir = .true.
      end if
    end if
    if (is_dir) then
      message = trim(path)//': is a directory, not a file'
      return
    end if
    open(newunit=unit, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      message = trim(path)//': cannot be opened'
      return
    end if

    nline = 0
    nrow = 0
    in_rows = .false.
    do
      read(unit, '(A)', iostat=ios) line
      if (is_iostat_end(ios)) exit
      if (ios /= 0) then
        write(message, '(A,A,I0,A,I0,A)') trim(path), ': read error after line ', nline, ' (iostat ', ios, ')'
        close(unit)
        return
      end if
      nline = nline + 1
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#') then
        if (in_rows) exit          ! end of the block lines
        cycle
      end if
      in_rows = .true.
      v = UNSET
      ios = 1
      if (starts_with_13_integers(line)) read(line, *, iostat=ios) v
      if (ios /= 0 .or. any(v == UNSET)) then
        write(message, '(A,A,I0,A)') trim(path), ': line ', nline, &
          ' is not 13 integers (new parent i0 i1 j0 j1 k0 k1 ni nj nk cells rank)'
        close(unit)
        return
      end if
      nrow = nrow + 1
      if (nrow > nb) then
        write(message, '(A,A,I0,A)') trim(path), ': more block lines than the ', nb, ' blocks of the mesh'
        close(unit)
        return
      end if
      b = v(1)
      if (b /= nrow) then
        write(message, '(A,A,I0,A,I0,A,I0,A,I0,A)') trim(path), ': line ', nline, ' lists block ', b, &
          ' where block ', nrow, ' is expected (blocks 1 to ', nb, ', in order)'
        close(unit)
        return
      end if
      if (any(v(9:11) /= blk_dims(:,b))) then
        write(message, '(A,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') trim(path), ': block ', b, ' is ', &
          v(9), ' x ', v(10), ' x ', v(11), ' cells in the map, ', &
          blk_dims(1,b), ' x ', blk_dims(2,b), ' x ', blk_dims(3,b), ' in the mesh'
        close(unit)
        return
      end if
      if (v(12) /= blk_ncells(b)) then
        write(message, '(A,A,I0,A,I0,A,I0,A)') trim(path), ': block ', b, ' has ', v(12), &
          ' cells in the map, ', blk_ncells(b), ' in the mesh'
        close(unit)
        return
      end if
      if (v(13) < 0 .or. v(13) >= mpi_size_) then
        write(message, '(A,A,I0,A,I0,A,I0,A)') trim(path), ': block ', b, ' is on rank ', v(13), &
          ', outside the ranks of the run (0 to ', mpi_size_ - 1, ')'
        close(unit)
        return
      end if
      owner(b) = v(13)
    end do
    close(unit)

    if (nrow /= nb) then
      write(message, '(A,A,I0,A,I0,A)') trim(path), ': ', nrow, ' block lines for the ', nb, ' blocks of the mesh'
      return
    end if
    if (maxval(owner) + 1 < mpi_size_ .and. nb >= mpi_size_) then
      write(message, '(A,A,I0,A,I0,A,A,I0,A,I0,A)') trim(path), ': the largest rank is ', maxval(owner), &
        ': the map is for ', maxval(owner) + 1, trim(merge(' rank, ', ' ranks,', maxval(owner) == 0)), &
        ' but the run has ', mpi_size_, ' ranks and the mesh ', nb, &
        ' blocks (not fewer than the ranks): a map for another number of ranks'
      return
    end if
    status = MAP_READ
  end subroutine parse_decomposition_map


  !> Internal: whether line starts with 13 integers, each an optional sign and
  !> digits, separated by blanks, tabs or a carriage return. What follows the
  !> 13th is not looked at. A list-directed read alone may take 8.5 for 8.
  logical function starts_with_13_integers(line) result(ok)
    character(len=*), intent(in) :: line
    ! Local
    integer :: i, ntok, ndig
    character :: c

    ok = .false.
    ntok = 0
    ndig = -1                                 ! -1 between tokens, else the digits of the token
    do i = 1, len(line)
      c = line(i:i)
      if (c == ' ' .or. c == achar(9) .or. c == achar(13)) then
        if (ndig == 0) return                 ! a sign alone
        if (ndig > 0 .and. ntok == 13) then
          ok = .true.
          return
        end if
        ndig = -1
      else if (ndig < 0) then                 ! first character of a token
        ntok = ntok + 1
        if (c == '+' .or. c == '-') then
          ndig = 0
        else if (c >= '0' .and. c <= '9') then
          ndig = 1
        else
          return
        end if
      else if (c >= '0' .and. c <= '9') then
        ndig = ndig + 1
      else
        return
      end if
    end do
    ok = (ntok == 13 .and. ndig > 0)
  end function starts_with_13_integers


  !> MPI_ALLREDUCE with MPI_SUM for a scalar real(R8).
  subroutine mpi_allreduce_sum_r8(local_val, global_val)
    real(R8), intent(in)  :: local_val
    real(R8), intent(out) :: global_val
#ifdef USE_MPI
    integer :: ierr
    call MPI_ALLREDUCE(local_val, global_val, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#else
    global_val = local_val
#endif
  end subroutine mpi_allreduce_sum_r8


  !> MPI_ALLREDUCE with MPI_MIN for a scalar real(R8).
  subroutine mpi_allreduce_min_r8(local_val, global_val)
    real(R8), intent(in)  :: local_val
    real(R8), intent(out) :: global_val
#ifdef USE_MPI
    integer :: ierr
    call MPI_ALLREDUCE(local_val, global_val, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#else
    global_val = local_val
#endif
  end subroutine mpi_allreduce_min_r8


  !> MPI_ALLREDUCE with MPI_MAX for a scalar real(R8).
  subroutine mpi_allreduce_max_r8(local_val, global_val)
    real(R8), intent(in)  :: local_val
    real(R8), intent(out) :: global_val
#ifdef USE_MPI
    integer :: ierr
    call MPI_ALLREDUCE(local_val, global_val, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#else
    global_val = local_val
#endif
  end subroutine mpi_allreduce_max_r8


  !> MPI_GATHER of one real(R8) per rank onto root. `arr` must be at least
  !> mpi_size_ long on root; off root its contents are undefined.
  subroutine mpi_gather_r8(local_val, arr)
    real(R8), intent(in)  :: local_val
    real(R8), intent(out) :: arr(:)
#ifdef USE_MPI
    integer :: ierr
    call MPI_GATHER(local_val, 1, MPI_DOUBLE_PRECISION, &
                    arr, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#else
    arr(1) = local_val
#endif
  end subroutine mpi_gather_r8


  !> MPI_ALLREDUCE with MPI_SUM for an array of real(R8): arr is overwritten with the global result.
  !> The send buffer is a copy of arr, not MPI_IN_PLACE.
  !> With gfortran the MPI sentinels in COMMON blocks (MPI_IN_PLACE, MPI_BOTTOM, MPI_STATUS_IGNORE,
  !> MPI_STATUSES_IGNORE, MPI_ERRCODES_IGNORE, MPI_ARGV_NULL, MPI_ARGVS_NULL) are not recognised while
  !> -fno-underscoring is set (cmake/SetFortranFlags.cmake): do not use them.
  subroutine mpi_allreduce_sum_r8_array(arr, n)
    integer, intent(in)     :: n
    real(R8), intent(inout) :: arr(n)
#ifdef USE_MPI
    integer :: ierr
    real(R8), allocatable :: send(:)
    send = arr
    call MPI_ALLREDUCE(send, arr, n, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_allreduce_sum_r8_array


  !> Distributed L2 norm: local sum of squares + MPI_ALLREDUCE SUM + sqrt.
  function mpi_allreduce_norm2(x, n) result(global_norm)
    integer, intent(in) :: n
    real(R8), intent(in) :: x(n)
    real(R8) :: global_norm
    real(R8) :: local_ss

    local_ss = dot_product(x, x)
#ifdef USE_MPI
    call mpi_allreduce_sum_r8(local_ss, global_norm)
    global_norm = sqrt(global_norm)
#else
    global_norm = sqrt(local_ss)
#endif
  end function mpi_allreduce_norm2


  !> MPI_REDUCE with MPI_SUM for a scalar real(R8) to root rank 0: val holds the sum on the root and is
  !> left as it is elsewhere, where the receive buffer is not significant. Every rank sends a copy of val:
  !> no buffer passed twice (an OUT argument cannot be aliased with another one) and no MPI_IN_PLACE.
  !> With gfortran the MPI sentinels in COMMON blocks (MPI_IN_PLACE, MPI_BOTTOM, MPI_STATUS_IGNORE,
  !> MPI_STATUSES_IGNORE, MPI_ERRCODES_IGNORE, MPI_ARGV_NULL, MPI_ARGVS_NULL) are not recognised while
  !> -fno-underscoring is set (cmake/SetFortranFlags.cmake): do not use them.
  subroutine mpi_reduce_sum_r8(val)
    real(R8), intent(inout) :: val
#ifdef USE_MPI
    integer :: ierr
    real(R8) :: send
    send = val
    call MPI_REDUCE(send, val, 1, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_reduce_sum_r8


  !> MPI_REDUCE with MPI_SUM for an array of real(R8) to root rank 0.
  !> Result is only valid on root. More efficient than ALLREDUCE when
  !> only root needs the result (e.g. for residual output). arr is left as it is elsewhere, where the
  !> receive buffer is not significant. Every rank sends a copy of arr: no buffer passed twice (an OUT
  !> argument cannot be aliased with another one) and no MPI_IN_PLACE.
  !> With gfortran the MPI sentinels in COMMON blocks (MPI_IN_PLACE, MPI_BOTTOM, MPI_STATUS_IGNORE,
  !> MPI_STATUSES_IGNORE, MPI_ERRCODES_IGNORE, MPI_ARGV_NULL, MPI_ARGVS_NULL) are not recognised while
  !> -fno-underscoring is set (cmake/SetFortranFlags.cmake): do not use them.
  subroutine mpi_reduce_sum_r8_array(arr, n)
    integer, intent(in)     :: n
    real(R8), intent(inout) :: arr(n)
#ifdef USE_MPI
    integer :: ierr
    real(R8), allocatable :: send(:)
    send = arr
    call MPI_REDUCE(send, arr, n, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_reduce_sum_r8_array


  !> Broadcast a logical value from root (rank 0) to all ranks.
  subroutine mpi_bcast_logical(val)
    logical, intent(inout) :: val
#ifdef USE_MPI
    integer :: ierr
    call MPI_BCAST(val, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_bcast_logical


  !> Broadcast an integer value from root (rank 0) to all ranks.
  subroutine mpi_bcast_integer(val)
    integer, intent(inout) :: val
#ifdef USE_MPI
    integer :: ierr
    call MPI_BCAST(val, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_bcast_integer


  !> MPI_BARRIER of every rank; nothing in serial or on one rank.
  subroutine mpi_barrier_all()
#ifdef USE_MPI
    integer :: ierr
    if (mpi_size_ > 1) then
      call MPI_BARRIER(MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr)
    end if
#endif
  end subroutine mpi_barrier_all


  !> Per-block values to root: vals(:, b) holds block b's values on
  !> the rank that owns b; root receives every block it does not own from its owner.
  !> Exact copies, so a total root forms from the columns in block order is the same at
  !> any rank count. Collective, outside any parallel region; off root vals is unchanged.
  subroutine mpi_gather_block_columns(vals)
    real(R8), intent(inout), contiguous :: vals(:,:)
#ifdef USE_MPI
    integer :: ierr, b, nreq
    integer, allocatable :: reqs(:), stats(:,:)

    if (mpi_size_ <= 1) return
    allocate(reqs(size(vals,2)), stats(MPI_STATUS_SIZE, size(vals,2)))
    nreq = 0
    do b = 1, size(vals,2)
      if (mpi_is_root .and. block_owner(b) /= 0) then
        nreq = nreq + 1
        call MPI_IRECV(vals(1,b), size(vals,1), MPI_DOUBLE_PRECISION, block_owner(b), TAG_BLOCK_GATHER, &
                       MPI_COMM_WORLD, reqs(nreq), ierr)
        call check_mpi_error(ierr)
      else if (.not. mpi_is_root .and. block_owner(b) == mpi_rank_) then
        nreq = nreq + 1
        call MPI_ISEND(vals(1,b), size(vals,1), MPI_DOUBLE_PRECISION, 0, TAG_BLOCK_GATHER, &
                       MPI_COMM_WORLD, reqs(nreq), ierr)
        call check_mpi_error(ierr)
      end if
    end do
    if (nreq > 0) then
      call MPI_WAITALL(nreq, reqs(1:nreq), stats(:,1:nreq), ierr)
      call check_mpi_error(ierr)
    end if
    deallocate(reqs, stats)
#endif
  end subroutine mpi_gather_block_columns


  !> Per-block segments to root: vals(off(b)+1 : off(b+1)) holds block b's
  !> values on the rank that owns b; root receives every segment of a block it does not own
  !> from that block's rank. Exact copies (the faces of a block are contiguous in bc order).
  !> Collective, outside any parallel region; off root vals is unchanged. Tag TAG_SEGMENT_GATHER.
  subroutine mpi_gather_block_segments(vals, off)
    real(R8), intent(inout), contiguous :: vals(:)
    integer,  intent(in) :: off(:)
#ifdef USE_MPI
    integer :: ierr, b, n, nreq
    integer, allocatable :: reqs(:), stats(:,:)

    if (mpi_size_ <= 1) return
    allocate(reqs(size(off) - 1), stats(MPI_STATUS_SIZE, size(off) - 1))
    nreq = 0
    do b = 1, size(off) - 1
      n = off(b+1) - off(b)
      if (n <= 0) cycle
      if (mpi_is_root .and. block_owner(b) /= 0) then
        nreq = nreq + 1
        call MPI_IRECV(vals(off(b)+1), n, MPI_DOUBLE_PRECISION, block_owner(b), TAG_SEGMENT_GATHER, &
                       MPI_COMM_WORLD, reqs(nreq), ierr)
        call check_mpi_error(ierr)
      else if (.not. mpi_is_root .and. block_owner(b) == mpi_rank_) then
        nreq = nreq + 1
        call MPI_ISEND(vals(off(b)+1), n, MPI_DOUBLE_PRECISION, 0, TAG_SEGMENT_GATHER, &
                       MPI_COMM_WORLD, reqs(nreq), ierr)
        call check_mpi_error(ierr)
      end if
    end do
    if (nreq > 0) then
      call MPI_WAITALL(nreq, reqs(1:nreq), stats(:,1:nreq), ierr)
      call check_mpi_error(ierr)
    end if
    deallocate(reqs, stats)
#endif
  end subroutine mpi_gather_block_segments


  !> mpi_gather_block_segments, then root's whole array to every rank (MPI_BCAST): every
  !> block's segment on every rank, exact copies. Collective.
  subroutine mpi_allgather_block_segments(vals, off)
    real(R8), intent(inout), contiguous :: vals(:)
    integer,  intent(in) :: off(:)
#ifdef USE_MPI
    integer :: ierr

    if (mpi_size_ <= 1) return
    call mpi_gather_block_segments(vals, off)
    call MPI_BCAST(vals, off(size(off)), MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_allgather_block_segments


  !> MPI_ALLREDUCE with MPI_MAX for an array of real(R8) (the Darcy sweep control,
  !> one decision on every rank): arr is overwritten with the result. The send buffer is a
  !> copy of arr, not MPI_IN_PLACE (as mpi_allreduce_sum_r8_array): with
  !> gfortran the MPI sentinels in COMMON blocks are not recognised while -fno-underscoring
  !> is set (cmake/SetFortranFlags.cmake).
  subroutine mpi_allreduce_max_r8_array(arr, n)
    integer, intent(in)     :: n
    real(R8), intent(inout) :: arr(n)
#ifdef USE_MPI
    integer :: ierr
    real(R8), allocatable :: send(:)
    if (mpi_size_ <= 1) return
    send = arr
    call MPI_ALLREDUCE(send, arr, n, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_allreduce_max_r8_array


  !> Broadcast an array of real(R8) from root (rank 0) to all ranks.
  subroutine mpi_bcast_real_array(arr, n)
    integer, intent(in)     :: n
    real(R8), intent(inout) :: arr(n)
#ifdef USE_MPI
    integer :: ierr
    if (mpi_size_ <= 1) return
    call MPI_BCAST(arr, n, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_bcast_real_array


  !> Broadcast an array of integers from root (rank 0) to all ranks.
  subroutine mpi_bcast_integer_array(arr, n)
    integer, intent(in)    :: n
    integer, intent(inout) :: arr(n)
#ifdef USE_MPI
    integer :: ierr
    if (mpi_size_ <= 1) return
    call MPI_BCAST(arr, n, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_bcast_integer_array


  !> The count of one message of block b, the product of factors (counts, each >= 0), as the default integer that an MPI
  !> call takes: multiplied in 64 bits, factor by factor, so that no product wraps. A count above huge(0) = 2**31 - 1, or
  !> one with a negative factor, stops the run (fuss_abort, exit code 1) with what and b in the message: a wrapped count
  !> would send another number of values than the receiver waits for. A zero factor gives 0 whatever the others are.
  integer function message_count(factors, what, b)
    use iso_fortran_env, only: int64
    integer, intent(in)          :: factors(:)
    character(len=*), intent(in) :: what
    integer, intent(in)          :: b
    integer(int64) :: p
    integer        :: i

    message_count = 0
    if ( any( factors == 0 ) ) return
    p = 1_int64
    do i = 1, size(factors)
      ! |p| <= 2**31 - 1 and |factor| <= 2**31 before this product: it holds in 64 bits
      p = p * int( factors(i), int64 )
      if ( p < 0_int64 .or. p > int( huge(message_count), int64 ) ) then
        write(*,'(A,A,A,I0,A,I0,A)') ' [ERROR] ', what, ' of block ', b, ': the count of one MPI message is ', &
          huge(message_count), ' values at most, and this one is larger (or has a negative factor)'
        call fuss_abort(1)
      endif
    enddo
    message_count = int( p )
  end function message_count


  !> n values of root to rank dest (blocking; tag TAG_IC_SCATTER): the receive is mpi_recv_from_root on dest. Outside
  !> any parallel region.
  subroutine mpi_send_to_rank(vals, n, dest)
    integer, intent(in)  :: n, dest
    real(R8), intent(in) :: vals(n)
#ifdef USE_MPI
    integer :: ierr
    call MPI_SEND(vals, n, MPI_DOUBLE_PRECISION, dest, TAG_IC_SCATTER, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_send_to_rank


  !> n values from root (blocking; tag TAG_IC_SCATTER), the k-th message root sends this rank with mpi_send_to_rank.
  !> Outside any parallel region.
  subroutine mpi_recv_from_root(vals, n)
    integer, intent(in)     :: n
    real(R8), intent(inout) :: vals(n)
#ifdef USE_MPI
    integer :: ierr
    call MPI_RECV(vals, n, MPI_DOUBLE_PRECISION, 0, TAG_IC_SCATTER, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_recv_from_root


  !> Broadcast a real(R8) value from root (rank 0) to all ranks.
  subroutine mpi_bcast_real(val)
    real(R8), intent(inout) :: val
#ifdef USE_MPI
    integer :: ierr
    call MPI_BCAST(val, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_bcast_real


  !> Broadcast a character string from root (rank 0) to all ranks: its length first, then its characters, so that every
  !> rank passes MPI_BCAST the count of root (MPI-4.1, section 6.4: the type signature must be the same on every
  !> process). The other ranks receive the string allocated to that length.
  subroutine mpi_bcast_chars(text)
    character(len=:), allocatable, intent(inout) :: text
    integer :: n
#ifdef USE_MPI
    integer :: ierr
#endif
    n = 0
    if (mpi_is_root .and. allocated(text)) n = len(text)
    call mpi_bcast_integer(n)
    if (.not. mpi_is_root) then
      if (allocated(text)) deallocate(text)
      allocate(character(len=n) :: text)
    end if
#ifdef USE_MPI
    if (n > 0) then
      call MPI_BCAST(text, n, MPI_CHARACTER, 0, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr)
    end if
#endif
  end subroutine mpi_bcast_chars


  !> Check MPI return code. Abort all ranks on error.
  subroutine check_mpi_error(ierr)
    integer, intent(in) :: ierr
#ifdef USE_MPI
    integer :: abort_ierr
    if (ierr /= 0) then
      write(*,'(A,I4,A,I6)') ' [RANK ', mpi_rank_, '] MPI error code: ', ierr
      call flush_output_units()
      call MPI_ABORT(MPI_COMM_WORLD, 1, abort_ierr)
    end if
#endif
  end subroutine check_mpi_error


  !> MPI-aware abort: prints message, writes out the output of this process (flush_output_units), then aborts all
  !> ranks. For an error that one rank finds alone, outside OpenMP regions, where no collective call can be reached
  !> (mpi_stop_all and mpi_stop_if_any are the stops of the errors that every rank, or the ranks together, can decide).
  subroutine mpi_abort_all(message)
    character(len=*), intent(in) :: message
#ifdef USE_MPI
    integer :: ierr
    write(*,'(A,I4,A,A)') ' [RANK ', mpi_rank_, '] ABORT: ', trim(message)
    call flush_output_units()
    call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
#else
    write(*,'(A,A)') ' ABORT: ', trim(message)
    call flush_output_units()
    error stop 1
#endif
  end subroutine mpi_abort_all


  !> Stop the run with exit code 1 (every stop of FUSS ends with 1; an earlier 1/2/3 contract is
  !> retired). `code` is kept so that the callers, hydra's among them (MF_Lib_Ablation.f90 Stop_Ablation), compile
  !> unchanged; it is NOT the exit code. The caller prints its own message first; `message` adds one line.
  !> This is the stop of an error that one rank, or some ranks, find on their own (a check of the rank's own blocks, a
  !> file that only rank 0 writes): with more than one rank it ends every rank through MPI_ABORT with 1, after flushing
  !> the output (as mpi_abort_all). An error that every rank finds from the same data stops with mpi_stop_all, one that
  !> some ranks find at a point that every rank reaches with mpi_stop_if_any: both write a STOP line on every rank and
  !> finalize MPI, which MPI_ABORT does not.
  !> MASTER THREAD ONLY with more than one rank: MPI is initialised MPI_THREAD_FUNNELED. Inside an OpenMP region use
  !> fuss_abort_in_thread.
  subroutine fuss_abort(code, message)
    integer, intent(in) :: code
    character(len=*), intent(in), optional :: message
#ifdef USE_MPI
    integer :: ierr
    if (mpi_size_ > 1) then
      if (present(message)) write(*,'(A,I0,A,A)') ' [RANK ', mpi_rank_, '] ABORT: ', trim(message)
      call flush_output_units()
      call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
    end if
#endif
    if (present(message)) write(*,'(A,A)') ' ABORT: ', trim(message)
    if (code /= 1) write(*,'(A,I0,A)') ' (stop requested with code ', code, ': every stop exits 1)'
    call flush_output_units()
    error stop 1
  end subroutine fuss_abort


  !> A fatal error found where the caller may be a worker thread of an OpenMP region; exit code 1. The caller
  !> prints its message first.
  !> - serial build, one rank, or the master thread: stop now (fuss_abort);
  !> - a worker thread with more than one rank may not call MPI (FUNNELED). A site that can finish the region safely
  !>   passes can_continue = .true. and continues after this call: the error is recorded and the master stops the run
  !>   after the region (fuss_abort_check). Any other site stops this process with exit code 1, as upstream's
  !>   stop_from_thread does; the launcher ends the other ranks.
  subroutine fuss_abort_in_thread(code, can_continue)
    integer, intent(in) :: code
    logical, intent(in), optional :: can_continue
#ifdef USE_MPI
    integer :: tid
    tid = 0
    !$ tid = omp_get_thread_num()
    if (mpi_size_ > 1 .and. tid /= 0) then
      if (present(can_continue)) then
        if (can_continue) then
          !$omp critical (fuss_abort_lock)
          if (fuss_abort_code == 0) fuss_abort_code = 1
          !$omp end critical (fuss_abort_lock)
          return
        end if
      end if
      flush(output_unit)
      error stop 1
    end if
#endif
    call fuss_abort(code)
  end subroutine fuss_abort_in_thread


  !> The master, after an OpenMP region whose worker threads may have recorded a
  !> fatal error (fuss_abort_in_thread): stop the run with that code.
  subroutine fuss_abort_check()
    if (fuss_abort_code /= 0) call fuss_abort(fuss_abort_code, &
      'a worker thread stopped the step above; ending the run after the parallel region')
  end subroutine fuss_abort_check


  !> Write out what this process still holds for output_unit and error_unit, before MPI_ABORT. MPI_ABORT makes only a
  !> "best attempt" to abort the processes (MPI-4.1, section 11.4.2) and need not end this one through the end of the
  !> Fortran program, where the run-time library writes out its units: a run without this call can lose the message,
  !> what it wrote before and the lines on error_unit. It writes out the units of this process only: what the other
  !> ranks still hold when the run is aborted is not written out by this call.
  subroutine flush_output_units()
    flush(output_unit)
    flush(error_unit)
  end subroutine flush_output_units


  !> Stop of every rank on an error that every rank has found, a decision taken on all ranks (the outcome of reading
  !> input.ini, which rank 0 broadcasts; a file that every rank reads, such as bc.txt): each rank prints the message and
  !> flushes its output, the ranks wait for each other, so that what any rank printed before (rank 0 the explanation of
  !> the error) is out before any rank ends, then the ranks finalize MPI and end with exit code 1. MPI_ABORT
  !> (mpi_abort_all) makes only a "best attempt" to abort the processes (MPI-4.1, section 11.4.2): with Intel MPI
  !> 2021.12 the launcher at times ends before writing out what the ranks printed (measured), and the first rank to
  !> call it can stop another one before that one prints. A program that ends normally calls MPI_FINALIZE in every
  !> process, which can then give an exit code (MPI-4.1, section 11.2.2).
  !> Precondition: every rank must reach this call on the same error, from the same data (files that every rank reads at
  !> set-up, the outcome of a broadcast), outside the parallel regions of OpenMP. A decision that can differ between ranks,
  !> such as one on the initial condition when each rank reads it itself (multigrid; Check_IC in Wrap_Setup), must be
  !> reduced first (mpi_stop_if_any); else the ranks that do not stop wait in their next collective call and the run hangs.
  subroutine mpi_stop_all(message)
    character(len=*), intent(in) :: message
#ifdef USE_MPI
    integer :: ierr
    write(*,'(A,I4,A,A)') ' [RANK ', mpi_rank_, '] STOP: ', trim(message)
    flush(output_unit)
    ! MPI_BARRIER returns at a rank only after every rank has entered it (MPI-4.1, section 6.3)
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)
    call MPI_FINALIZE(ierr)
#else
    write(*,'(A,A)') ' STOP: ', trim(message)
    flush(output_unit)
#endif
    error stop 1
  end subroutine mpi_stop_all

  !> Stop of the ranks on an error that only some of them can find (the initial condition or the restart solution when
  !> each rank reads it, a file that a rank opens for its blocks): every rank calls this routine, found true on the ranks
  !> that found the error. The largest of the flag decides; the lowest rank that found the error writes detail (with its
  !> rank when the run has more than one), then every rank stops together with mpi_stop_all(message). Without an error it
  !> returns after one MPI_ALLREDUCE. Not for OpenMP regions.
  subroutine mpi_stop_if_any(found, message, detail)
    logical,          intent(in) :: found     !< The verdict of this rank
    character(len=*), intent(in) :: message   !< The line of the stop, as mpi_stop_all gives it
    character(len=*), intent(in) :: detail    !< What this rank found, written by the first rank that found it
    ! Local
    real(R8) :: flag, flag_all, first

    flag = 0.0_R8
    if (found) flag = 1.0_R8
    call mpi_allreduce_max_r8(flag, flag_all)
    if (flag_all <= 0.0_R8) return
    call mpi_allreduce_min_r8(merge(real(mpi_rank_, R8), huge(1.0_R8), found), first)
    if (found .and. nint(first) == mpi_rank_) then
      if (mpi_size_ > 1) then
        write(*,'(A,I0,A)') trim(detail)//' (rank ', mpi_rank_, ')'
      else
        write(*,'(A)') trim(detail)
      end if
    end if
    call mpi_stop_all(message)

  end subroutine mpi_stop_if_any


  !> Stop of the ranks on an error that each rank looks for in its own blocks, named as a run on one rank names it:
  !> every rank calls this routine with key = the position of its first finding in the scan order of a run on one rank
  !> (huge(1.0_R8): none; integer values, exact below 2**53). The smallest key decides; the rank that holds it (the
  !> lowest, when the blocks are on every rank) writes detail without a rank, the text of a run on one rank, then every
  !> rank stops together with mpi_stop_all(message). Without an error it returns after one MPI_ALLREDUCE. Not for
  !> OpenMP regions.
  subroutine mpi_stop_first(key, message, detail)
    real(R8),         intent(in) :: key       !< The position of this rank's first finding, huge(1.0_R8) for none
    character(len=*), intent(in) :: message   !< The line of the stop, as mpi_stop_all gives it
    character(len=*), intent(in) :: detail    !< What this rank found first
    ! Local
    real(R8) :: kmin, first

    call mpi_allreduce_min_r8(key, kmin)
    if (kmin >= huge(1.0_R8)) return
    call mpi_allreduce_min_r8(merge(real(mpi_rank_, R8), huge(1.0_R8), key == kmin), first)
    if (key == kmin .and. nint(first) == mpi_rank_) write(*,'(A)') trim(detail)
    call mpi_stop_all(message)

  end subroutine mpi_stop_first


  !> Stop of the process from inside an OpenMP parallel region (the time step state check), where no MPI call is allowed
  !> (MPI is FUNNELED): writes the message, writes out the output (output_unit), and ends this process with exit code 1;
  !> the launcher ends the other ranks.
  subroutine stop_from_thread(message)
    character(len=*), intent(in) :: message

    write(*,'(A,I4,A,A)') ' [RANK ', mpi_rank_, '] STOP: ', trim(message)
    flush(output_unit)
    stop 1

  end subroutine stop_from_thread


end module FUSS_Mod_MPI
