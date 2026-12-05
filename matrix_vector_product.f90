! Array sections: rowbuf(:, irow) and rbuf(:, cur) are contiguous, so
!                 the compiler should not make temporary copies. The 
!                 asynchronous attributes help to keep that safe.

      program main
      use mpi_f08
      implicit none
      integer, parameter :: TAG_STOP = 0
      integer :: nrows, ncols, dims(2)
      integer :: irow, icol, rank, nprocs, dst, nworkers
      integer :: cur, nxt, slot, cnt, tag
      real(8), allocatable, asynchronous :: rowbuf(:,:), rbuf(:,:), mvp(:)
      real(8), allocatable :: vec(:)
      real(8), asynchronous :: res(2)
      type(mpi_request), allocatable :: s_reqs(:), r_reqs(:)
      type(mpi_request) :: r_req, ws_req(2)
      type(mpi_status) :: mstatus

      call mpi_init()
      call mpi_comm_size(MPI_COMM_WORLD, nprocs)
      call mpi_comm_rank(MPI_COMM_WORLD, rank)

      ! If number of workers is less than 2, there is no worker.
      if (nprocs .lt. 2) then
         if (rank .eq. 0) print *, "Need at least 2 MPI ranks."
         call mpi_finalize()
         stop 1
      end if

      ! Rank 0 parses the command line; the sizes are then broadcast.
      if (rank .eq. 0) call parse_args(dims)
      call mpi_bcast(dims, 2, MPI_INTEGER, 0, MPI_COMM_WORLD)
      if (dims(1) .le. 0 .or. dims(2) .le. 0) then
         call mpi_finalize()
         stop 1
      end if

      nrows = dims(1)
      ncols = dims(2)

      nworkers = min(nrows, nprocs - 1)

      allocate(vec(ncols))   
      if (rank .eq. 0) then
         allocate(rowbuf(ncols, nrows), mvp(nrows))
         ! Row irow of the matrix is stored in rowbuf(:, irow).
         rowbuf = 0.0d0
         if (nrows .eq. ncols) then
            do irow = 1, nrows
               rowbuf(irow, irow) = 1.0d0          ! identity matrix
            end do
         else
            do irow = 1, nrows
               do icol = 1, ncols
                  rowbuf(icol, irow) = real(irow * icol, kind=8)
               end do
            end do
         end if
         vec = 2.0d0
      end if

      ! Broadcast the vector to all ranks.
      call mpi_bcast(vec, ncols, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD)

      if (rank .eq. 0) then
         allocate(s_reqs(nrows), r_reqs(nrows))
         ! Post all result receives first: tag = row index, buffer = mvp(irow).
         do irow = 1, nrows
            dst = 1 + mod(irow - 1, nprocs - 1)
            call mpi_irecv(mvp(irow), 1, MPI_DOUBLE_PRECISION, dst, &
                           irow, MPI_COMM_WORLD, r_reqs(irow))
         end do
         ! Non-blocking sends for all the rows.
         ! Hand out all rows round-robin to ranks 1..nprocs-1.
         do irow = 1, nrows
            dst = 1 + mod(irow - 1, nprocs - 1)
            call mpi_isend(rowbuf(:,irow), ncols, MPI_DOUBLE_PRECISION, dst, &
                           irow, MPI_COMM_WORLD, s_reqs(irow))
         end do
         call mpi_waitall(nrows, r_reqs, MPI_STATUSES_IGNORE)
         call mpi_waitall(nrows, s_reqs, MPI_STATUSES_IGNORE)
         ! Tell all workers to stop.
         do dst = 1, nworkers
            call mpi_send(vec, 0, MPI_DOUBLE_PRECISION, dst, TAG_STOP, MPI_COMM_WORLD)
         end do
         print *, "Result:", mvp
      else if (rank .le. nworkers) then
         allocate(rbuf(ncols, 2))
         ws_req = MPI_REQUEST_NULL
         cur = 1
         cnt = 0
         call mpi_irecv(rbuf(:, cur), ncols, MPI_DOUBLE_PRECISION, 0, &
                        MPI_ANY_TAG, MPI_COMM_WORLD, r_req)
         do
            call mpi_wait(r_req, mstatus)
            if (mstatus%MPI_TAG .eq. TAG_STOP) exit
            tag = mstatus%MPI_TAG
            ! Prefetch the next row (or the stop message) while computing.
            nxt = 3 - cur
            call mpi_irecv(rbuf(:, nxt), ncols, MPI_DOUBLE_PRECISION, 0, &
                           MPI_ANY_TAG, MPI_COMM_WORLD, r_req)
            ! Reuse a result slot only after its previous send has completed.
            slot = mod(cnt, 2) + 1
            call mpi_wait(ws_req(slot), MPI_STATUS_IGNORE)
            res(slot) = 0.0d0
            do icol = 1, ncols
               res(slot) = res(slot) + vec(icol) * rbuf(icol, cur)
            end do
            call mpi_isend(res(slot), 1, MPI_DOUBLE_PRECISION, 0, tag, &
                           MPI_COMM_WORLD, ws_req(slot))
            cur = nxt
            cnt = cnt + 1
         end do
         call mpi_waitall(2, ws_req, MPI_STATUSES_IGNORE)
      end if

      call mpi_finalize()
      
      contains
      
      subroutine parse_args(d)
      integer, intent(out) :: d(2)
      character(len=32) :: arg
      integer :: k, ios, st
      d = [2, 2]                                  ! defaults
      if (command_argument_count() .eq. 0) return
      if (command_argument_count() .ne. 2) then
         print *, "Usage: mpirun -np P ./mvp nrows ncols"
         d = 0
         return
      end if
      do k = 1, 2
         call get_command_argument(k, arg, status=st)
         read(arg, *, iostat=ios) d(k)
         if (st .ne. 0 .or. ios .ne. 0 .or. d(k) .le. 0) then
            print *, "Invalid argument: ", trim(arg), &
                     " (expected a positive integer)"
            d = 0
            return
         end if
      end do
      end subroutine parse_args
      end program main
