!=======================================================================
! Program:  main
! Purpose:  Distributed matrix-vector product   y = A * x
!
!           Rank 0 (master) holds the full matrix A as rowbuf(:, irow)
!           — Fortran column-major, so each "row" is a contiguous
!           column of length ncols — and the result vector mvp.  The
!           matrix and the vector x are distributed to the workers
!           (ranks 1 .. nworkers), each of which computes one or more
!           dot products y_i = A(i,:)·x and returns the scalar y_i.
!
! Method
! ------
!   The rows of A are dealt out round-robin:
!
!       nworkers = min(nrows, nprocs - 1)
!       dst(irow) = 1 + mod(irow - 1, nprocs - 1)
!
!   so every worker receives either floor(nrows/nw) or
!   ceil(nrows/nw) rows, and rows 1, 2, 3, … go to workers
!   1, 2, 3, …, 1, 2, 3, … in turn.  Extra ranks beyond nworkers
!   (rank > nrows when nrows < nprocs-1) do no work and simply
!   finalize.
!
! Master schedule
! ---------------
!   1. Post nrows Irecv calls, one per row, buffer mvp(irow),
!      source = dst(irow), tag = irow.
!   2. Post nrows Isend calls, one per row, buffer rowbuf(:, irow),
!      destination = dst(irow), tag = irow.
!   3. MPI_Waitall on the nrows receives, then on the nrows sends.
!      (Posting all receives first prevents send-side deadlock.)
!   4. Send a zero-count TAG_STOP to each worker.
!   5. Print the assembled mvp.
!
! Worker schedule (double-buffered pipeline)
! ------------------------------------------
!   The worker keeps two row buffers, rbuf(:, cur) and rbuf(:, nxt),
!   and two result slots, res(1) and res(2).  It alternates them:
!
!       post irecv  rbuf(:, cur)                 (MPI_ANY_TAG)
!       loop:
!         wait       irecv → mstatus
!         if mstatus%MPI_TAG == TAG_STOP: exit
!         post irecv  rbuf(:, nxt)               (prefetch next row)
!         wait       ws_req(slot)                (previous send done?)
!         res(slot) = dot(vec, rbuf(:, cur))
!         post isend  res(slot), tag = received tag
!         cur ⇄ nxt ;  slot = mod(cnt, 2) + 1
!       waitall      ws_req(1:2)
!
!   Posting the next irecv *before* the local dot product overlaps
!   the row transfer with computation: while the worker multiplies,
!   the next row is already in flight.  Waiting on ws_req(slot)
!   before overwriting res(slot) guarantees that the send of the
!   *previous* result from that slot has completed.
!
! Communication map
! -----------------
!   | Direction        | Operation | Count  | Tag           | Buffer          |
!   |------------------|-----------|--------|---------------|-----------------|
!   | master → workers | Bcast     | ncols  | —             | vec             |
!   | master → workers | Bcast     | 2      | —             | dims            |
!   | master → worker  | Isend     | ncols  | irow          | rowbuf(:, irow) |
!   | worker → master  | Isend     | 1      | irow          | res(slot)       |
!   | master → worker  | Send      | 0      | TAG_STOP (=0) | vec (unused)    |
!
!   Tags carry the row index, so worker→master results need no
!   bookkeeping beyond MPI's own tag matching.  MPI's non-overtaking
!   guarantee (messages between a fixed (src, dst, comm) pair arrive
!   in the order they were sent) means the rows reach each worker in
!   row order and the TAG_STOP arrives only after every row.
!
! Input
! -----
!   Command line:  <nrows> <ncols>
!       nrows, ncols  — dimensions of A (positive integers).
!       Default: 2 2 if no arguments are given.  Read on rank 0
!       and broadcast to all ranks.
!
!   Test data (rank 0 only):
!       A = I                  if nrows == ncols
!       A(i, j) = i * j        otherwise
!       x = 2.0
!   so the exact result is y_i = 2 * sum_j A(i,j).
!
! Output
! ------
!   Rank 0 prints the assembled result vector mvp on stdout.
!
! Build / run
! -----------
!   mpif90 -std=f2008 -O2 matrix_vector_product.f90 -o mvp
!   mpirun -np <P> ./mvp <nrows> <ncols>
!
!   At least two ranks are required (one master, one worker);
!   otherwise the program exits with status 1 after printing a
!   diagnostic.
!
! Non-blocking buffer safety
! --------------------------
!   rowbuf, rbuf, mvp and res are all declared ASYNCHRONOUS.  The
!   compiler is thereby told that these variables may be modified
!   "behind its back" between the initiation and completion of a
!   non-blocking MPI call, which prevents it from assuming anything
!   about their values across the MPI call boundaries.
!
!   The row buffers passed to MPI (rowbuf(:, irow) on the master,
!   rbuf(:, cur) on the workers) are columns of a Fortran array, so
!   they are unit-stride and contiguous — no temporary copy is made
!   by the compiler, which is required for the buffer that MPI sees
!   to be the same memory the code uses.
!
! Caveats
! -------
!   * The row index is used as the MPI tag.  MPI guarantees tags up
!     to at least MPI_TAG_UB, which is at least 32767 in every
!     implementation; nrows > MPI_TAG_UB would therefore fail.
!   * The matrix, the vector and the result vector are all held in
!     full only on rank 0; the workers are pure row-compute servers.
!     Memory on the master is O(nrows*ncols), so this "distributed"
!     MVP scales its work, not its memory.
!   * With the default 2×2 argument, the exact result is
!         y = A * x   where   A = [[1,2],[2,4]]   and   x = [2,2]
!     i.e.   y = [6, 12].
!=======================================================================
      program main
      use mpi_f08
      use, intrinsic :: iso_fortran_env, only: r8 => real64, &
                                               i4 => int32,  &
                                               i8 => int64
      implicit none

      !---- Protocol constants --------------------------------------------
      ! Tag carried by the zero-count stop message sent to each worker.
      integer(kind=i4), parameter :: TAG_STOP = 0_i4

      !---- MPI error code -------------------------------------------------
      ! Returned by every MPI call; checked with check_mpi_error.
      integer(kind=i4) :: ierr

      !---- Matrix dimensions ---------------------------------------------
      ! Number of rows of A.
      integer(kind=i4) :: nrows
      ! Number of columns of A.
      integer(kind=i4) :: ncols
      ! Packaged (nrows, ncols) for the broadcast from rank 0.
      integer(kind=i4) :: dims(2)

      !---- Loop / rank bookkeeping ---------------------------------------
      ! Row index in the master's send / receive loops.
      integer(kind=i4) :: irow
      ! Column index inside the worker's dot product.
      integer(kind=i4) :: icol
      ! This rank in MPI_COMM_WORLD.
      integer(kind=i4) :: rank
      ! Size of MPI_COMM_WORLD.
      integer(kind=i4) :: nprocs
      ! Destination rank (1 .. nprocs-1) for row irow.
      integer(kind=i4) :: dst
      ! Ranks actually doing work: min(nrows, nprocs-1).
      integer(kind=i4) :: nworkers
      ! Current buffer index (1 or 2) in the worker's double buffer.
      integer(kind=i4) :: cur
      ! Prefetch buffer index, 3 - cur.
      integer(kind=i4) :: nxt
      ! Result slot (1 or 2) whose previous send has completed.
      integer(kind=i4) :: slot
      ! Iterations completed by the worker (drives slot alternation).
      integer(kind=i4) :: cnt
      ! Tag of the last received message (row index, or TAG_STOP).
      integer(kind=i4) :: tag

      !---- Buffers (async: MPI touches them outside the compiler's view)
      ! Master: row irow of A lives in rowbuf(:, irow).
      real(kind=r8), allocatable, asynchronous :: rowbuf(:,:)
      ! Worker: two row buffers, rbuf(:, cur) and rbuf(:, nxt).
      real(kind=r8), allocatable, asynchronous :: rbuf(:,:)
      ! Master: assembled result y = A*x, one entry per row.
      real(kind=r8), allocatable, asynchronous :: mvp(:)
      ! Input vector x, broadcast from rank 0 to every rank.
      real(kind=r8), allocatable :: vec(:)
      ! Worker: two result slots, alternating to overlap send / compute.
      real(kind=r8), asynchronous :: res(2)

      !---- MPI request / status objects ----------------------------------
      ! Master: one pending Isend per row.
      type(mpi_request), allocatable :: s_reqs(:)
      ! Master: one pending Irecv per row.
      type(mpi_request), allocatable :: r_reqs(:)
      ! Worker: pending Irecv for the row currently being prefetched.
      type(mpi_request) :: r_req
      ! Worker: two pending Isends, one per result slot.
      type(mpi_request) :: ws_req(2)
      ! Status of the most recent receive (source and tag).
      type(mpi_status) :: mstatus

      !====================================================================
      ! Initialization (all ranks)
      !====================================================================
      call MPI_Init(ierr)
      call check_mpi_error(ierr, "MPI_Init")
      call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierr)
      call check_mpi_error(ierr, "MPI_Comm_size")
      call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
      call check_mpi_error(ierr, "MPI_Comm_rank")

      ! Need at least one master and one worker.
      if (nprocs .lt. 2) then
         if (rank .eq. 0) print *, "Need at least 2 MPI ranks."
         call MPI_Finalize(ierr)
         error stop 1
      end if

      ! Rank 0 parses the command line; the sizes are then broadcast.
      if (rank .eq. 0) call parse_args(dims)
      call MPI_Bcast(dims, 2_i4, MPI_INTEGER, 0_i4, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr, "MPI_Bcast (dims)")
      if (dims(1) .le. 0 .or. dims(2) .le. 0) then
         call MPI_Finalize(ierr)
         error stop 1
      end if

      nrows    = dims(1)
      ncols    = dims(2)
      nworkers = min(nrows, nprocs - 1)

      allocate(vec(ncols))
      if (rank .eq. 0) then
         allocate(rowbuf(ncols, nrows), mvp(nrows))
         ! Row irow of the matrix is stored in rowbuf(:, irow).
         rowbuf = 0.0_r8
         if (nrows .eq. ncols) then
            do irow = 1, nrows
               rowbuf(irow, irow) = 1.0_r8          ! identity matrix
            end do
         else
            do irow = 1, nrows
               do icol = 1, ncols
                  rowbuf(icol, irow) = real(irow * icol, kind=r8)
               end do
            end do
         end if
         vec = 2.0_r8
      end if

      ! Broadcast the vector to all ranks.
      call MPI_Bcast(vec, ncols, MPI_DOUBLE_PRECISION, 0_i4, &
                     MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr, "MPI_Bcast (vec)")

      !====================================================================
      ! MASTER (rank 0)
      !====================================================================
      if (rank .eq. 0) then
         allocate(s_reqs(nrows), r_reqs(nrows))

         ! Post all result receives first: tag = row index, buffer mvp(irow).
         do irow = 1, nrows
            dst = 1 + mod(irow - 1, nprocs - 1)
            call MPI_Irecv(mvp(irow), 1_i4, MPI_DOUBLE_PRECISION, dst, &
                           irow, MPI_COMM_WORLD, r_reqs(irow), ierr)
            call check_mpi_error(ierr, "MPI_Irecv (master)")
         end do

         ! Non-blocking sends for all the rows, round-robin to workers.
         do irow = 1, nrows
            dst = 1 + mod(irow - 1, nprocs - 1)
            call MPI_Isend(rowbuf(:,irow), ncols, MPI_DOUBLE_PRECISION, &
                           dst, irow, MPI_COMM_WORLD, s_reqs(irow), ierr)
            call check_mpi_error(ierr, "MPI_Isend (master)")
         end do

         call MPI_Waitall(nrows, r_reqs, MPI_STATUSES_IGNORE, ierr)
         call check_mpi_error(ierr, "MPI_Waitall (recv)")
         call MPI_Waitall(nrows, s_reqs, MPI_STATUSES_IGNORE, ierr)
         call check_mpi_error(ierr, "MPI_Waitall (send)")

         ! Tell all workers to stop.
         do dst = 1, nworkers
            call MPI_Send(vec, 0_i4, MPI_DOUBLE_PRECISION, dst, &
                          TAG_STOP, MPI_COMM_WORLD, ierr)
            call check_mpi_error(ierr, "MPI_Send (stop)")
         end do

         print *, "Result:", mvp

      !====================================================================
      ! WORKERS (ranks 1 .. nworkers)
      !====================================================================
      else if (rank .le. nworkers) then
         allocate(rbuf(ncols, 2))
         ws_req = MPI_REQUEST_NULL
         cur = 1
         cnt = 0

         call MPI_Irecv(rbuf(:, cur), ncols, MPI_DOUBLE_PRECISION, 0_i4, &
                        MPI_ANY_TAG, MPI_COMM_WORLD, r_req, ierr)
         call check_mpi_error(ierr, "MPI_Irecv (worker init)")

         do
            call MPI_Wait(r_req, mstatus, ierr)
            call check_mpi_error(ierr, "MPI_Wait (worker recv)")

            if (mstatus%MPI_TAG .eq. TAG_STOP) exit
            tag = mstatus%MPI_TAG

            ! Prefetch the next row (or the stop message) while computing.
            nxt = 3 - cur
            call MPI_Irecv(rbuf(:, nxt), ncols, MPI_DOUBLE_PRECISION, 0_i4, &
                           MPI_ANY_TAG, MPI_COMM_WORLD, r_req, ierr)
            call check_mpi_error(ierr, "MPI_Irecv (worker prefetch)")

            ! Reuse a result slot only after its previous send completed.
            slot = mod(cnt, 2) + 1
            call MPI_Wait(ws_req(slot), MPI_STATUS_IGNORE, ierr)
            call check_mpi_error(ierr, "MPI_Wait (worker slot)")

            res(slot) = 0.0_r8
            do icol = 1, ncols
               res(slot) = res(slot) + vec(icol) * rbuf(icol, cur)
            end do

            call MPI_Isend(res(slot), 1_i4, MPI_DOUBLE_PRECISION, 0_i4, &
                           tag, MPI_COMM_WORLD, ws_req(slot), ierr)
            call check_mpi_error(ierr, "MPI_Isend (worker)")

            cur = nxt
            cnt = cnt + 1
         end do

         call MPI_Waitall(2_i4, ws_req, MPI_STATUSES_IGNORE, ierr)
         call check_mpi_error(ierr, "MPI_Waitall (worker)")
      end if

      call MPI_Finalize(ierr)

      contains

      !--------------------------------------------------------------------
      ! Parse the command line.  Defaults to 2 x 2; on any error, sets
      ! d = 0 so the caller can exit cleanly after the broadcast.
      !--------------------------------------------------------------------
      subroutine parse_args(d)
         integer(kind=i4), intent(out) :: d(2)
         character(len=32) :: arg
         integer(kind=i4)  :: k, ios, st
         d = [2_i4, 2_i4]                            ! defaults
         if (command_argument_count() .eq. 0) return
         if (command_argument_count() .ne. 2) then
            print *, "Usage: mpirun -np P ./mvp nrows ncols"
            d = 0_i4
            return
         end if
         do k = 1_i4, 2_i4
            call get_command_argument(k, arg, status=st)
            read(arg, *, iostat=ios) d(k)
            if (st .ne. 0 .or. ios .ne. 0 .or. d(k) .le. 0) then
               print *, "Invalid argument: ", trim(arg), &
                        " (expected a positive integer)"
               d = 0_i4
               return
            end if
         end do
      end subroutine parse_args

      !--------------------------------------------------------------------
      ! Abort with a clear message if an MPI call returned an error.
      !--------------------------------------------------------------------
      subroutine check_mpi_error(ierr, msg)
         integer(kind=i4), intent(in) :: ierr
         character(*),     intent(in) :: msg
         integer(kind=i4) :: abort_ierr
         if (ierr .ne. MPI_SUCCESS) then
            write(*,'(A,X,A,X,A,I0)') "MPI error in", trim(msg), ":", ierr
            call MPI_Abort(MPI_COMM_WORLD, ierr, abort_ierr)
            error stop 1
         end if
      end subroutine check_mpi_error

      end program main
