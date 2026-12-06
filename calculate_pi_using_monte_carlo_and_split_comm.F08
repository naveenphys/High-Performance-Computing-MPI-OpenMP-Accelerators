!==============================================================================
! Monte-Carlo PI estimator — MPI parallel version.
! The program estimates Pi by the Monte-Carlo hit-or-miss (dart-throwing)
! method. Points are drawn uniformly from [0,1) X [0,1), and mapped to a
! unit square [-1,1) X [-1,1), and the fraction falling inside the unit
! circle is proportional to PI/4.
! A single GC_ROOT g_rank generates the random numbers and distributes
! them in batches; all other ranks (workers) consume the batches and
! evaluate the hit test. The estimate is finalized when either the absolute
! error falls below ERRCTRL or the sample budget SAMPLE_LIMIT is exhausted.
!
! Technical details:
! Language / standard: Fortran 2008 (uses iso_fortran_env, pure, asynchronous)
! Parallel API:        MPI Forum Fortran 2008 interface (use mpi_f08)
! Internal procedures: check_hit, check_mpi_error
! Build requirements:  An MPI-3 (or later) implementation with mpi_f08 modules
!                      e.g. mpif90 -std=f2008 <prog_name>.F -o <prog_name>
! Run requirements:    At least 2 MPI ranks (mpirun -np <N> ./mcpi, N >= 2)
!
! Master-Worker Design Pattern:
! Rank GC_ROOT (= 0) generates uniform random numbers and serves
! batch requests from all other ranks.  Workers form a separate
! communicator (comm_work) for the collective reductions and iterate:
!
!     REQ  (worker -> master)   TAG_REQ, 1 x MPI_DOUBLE_PRECISION (dummy)
!     DSP  (master -> worker)   TAG_DSP, 2 X QUANTUM x MPI_DOUBLE_PRECISION
!     STP  (worker -> master)   TAG_STP, 1 x MPI_DOUBLE_PRECISION (mc_pi)
!
! Termination: |mc_pi - MATH_PI| <= ERRCTRL, or the sample budget is
! exhausted.  Only the worker-root (w_rank == WC_ROOT) sends TAG_STP.
!==============================================================================
      program main
      use mpi_f08
      use, intrinsic :: iso_fortran_env, only: r8 => real64,                  &
                                               i4 => int32,                   &
                                               i8 => int64
      implicit none

      !---- Mathematical constants --------------------------------------------
      real(kind=r8),    parameter :: MATH_PI      = 4.0_r8 * atan(1.0_r8)

      !---- Tunable parameters ------------------------------------------------
      ! Check https://en.wikipedia.org/wiki/Monte_Carlo_integration
      ! The error in Monte-Carlo integration scales as as 1/sqrt(N).
      real(kind=r8),    parameter :: ERRCTRL      = 1.0e-8_r8
      integer(kind=i8), parameter :: SAMPLE_LIMIT = 1000000000000_i8 !1e12

      !---- Fixed communication protocol constants ----------------------------
      integer(kind=i4), parameter :: GC_ROOT = 0 ! Root of MPI_COMM_WORLD.
      integer(kind=i4), parameter :: WC_ROOT = 0 ! Root of comm_work.
      integer(kind=i4), parameter :: QUANTUM = 16384_i4
      integer(kind=i4), parameter :: TAG_REQ = 200
      integer(kind=i4), parameter :: TAG_DSP = 201
      integer(kind=i4), parameter :: TAG_STP = 202
      integer(kind=i8), parameter :: I_PRINT = 1000_i8

      !---- Locals ------------------------------------------------------------
      ! MPI / allocate status code; every call checked.
      integer(kind=i4) :: ierr
      ! Rank in MPI_COMM_WORLD.
      integer(kind=i4) :: g_rank
      ! Rank in comm_work.
      integer(kind=i4) :: w_rank
      ! Size of MPI_COMM_WORLD.
      integer(kind=i4) :: g_npes
      ! Size of comm_work.
      integer(kind=i4) :: w_npes
      ! Ranks excluded from worker group: (/GLOBAL_MASTER/).
      integer(kind=i4) :: nw_ranks(1)
      ! Size of the RNG seed array (from random_seed).
      integer(kind=i4) :: rng_seed_len
      ! Bytes per MPI_INTEGER (diagnostic print only).
      integer(kind=i4) :: mpi_int_size
#if !defined USE_COUNT_OP
      ! Dummy i4 variable
      integer(kind=i4) :: i4_dummy
#endif /* USE_COUNT_OP */
      ! Completed batch iterations (drives gated progress print).
      integer(kind=i8) :: niter
      ! Hits on this worker.
      integer(kind=i8) :: loc_nhits
      ! Hits summed over all workers.
      integer(kind=i8) :: gbl_nhits
      ! Number of samples on this worker.
      integer(kind=i8) :: loc_nsamp
      ! Number of samples summed over all workers.
      integer(kind=i8) :: gbl_nsamp
      ! Monte-Carlo estimate of PI.
      real(kind=r8)    :: mc_pi
      ! |mc_pi - MATH_PI|.
      real(kind=r8)    :: error
      ! Zeroed payload sent with TAG_REQ.
      real(kind=r8)    :: r8_dummy
      ! Master-side receive buffer (dummy on REQ, PI on STP).
      real(kind=r8)    :: r8_cargo
      ! Start and end time for a block of code.
      real(kind=r8)    :: tbeg, tend
      ! RNG seed fetched by master, printed, freed.
      integer(kind=i4), allocatable :: rng_seed(:)
      ! (QUANTUM, 2) uniform samples, mapped to [-1,1) on workers.
      real(kind=r8),    allocatable :: rnd_nums(:,:)
      ! Receive status; source and tag used by the master.
      type(mpi_status) :: mstatus
      ! Global group.
      type(mpi_group)  :: gc_group
      ! Master-excluded worker group.
      type(mpi_group)  :: wc_group
      ! Worker-only communicator; MPI_COMM_NULL on the master.
      type(mpi_comm)   :: comm_work

      !========================================================================
      ! Initialization (all ranks)
      !========================================================================
      call MPI_Init(ierr)
      call check_mpi_error(ierr, "MPI_Init")
      call MPI_Comm_rank(MPI_COMM_WORLD, g_rank,   ierr)
      call check_mpi_error(ierr, "MPI_Comm_rank")
      call MPI_Comm_size(MPI_COMM_WORLD, g_npes, ierr)
      call check_mpi_error(ierr, "MPI_Comm_size")

      if (g_npes .lt. 2) then
         if (g_rank .eq. GC_ROOT) then
            write(*,*) "Error: at least 2 MPI ranks required."
         end if
         call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
      end if

      ! The following datatypes are optional
      ! MPI_INTEGER1 :: 'integer*1'
      ! MPI_INTEGER2 :: 'integer*2'
      ! MPI_INTEGER4 :: 'integer*4'
      ! MPI_INTEGER8 :: 'integer*8'
      ! MPI_INTEGER16:: 'integer*16'
      if (g_rank == GC_ROOT) then
         call MPI_Type_size(MPI_INTEGER,  mpi_int_size, ierr)
         call check_mpi_error(ierr, "MPI_Type_size")
         write(*,'(A,I0,A)') "Size of MPI_INTEGER:  ", mpi_int_size, " bytes"
         call MPI_Type_size(MPI_INTEGER4, mpi_int_size, ierr)
         call check_mpi_error(ierr, "MPI_Type_size")
         write(*,'(A,I0,A)') "Size of MPI_INTEGER4: ", mpi_int_size, " bytes"
         call MPI_Type_size(MPI_INTEGER8, mpi_int_size, ierr)
         call check_mpi_error(ierr, "MPI_Type_size")
         write(*,'(A,I0,A)') "Size of MPI_INTEGER8: ", mpi_int_size, " bytes"
      end if


      !========================================================================
      ! Derive worker communicator.
      !========================================================================
      ! 1. Get the group of processes in MPI_COMM_WORLD.
      call MPI_Comm_group(MPI_COMM_WORLD, gc_group, ierr)
      call check_mpi_error(ierr, "MPI_Comm_group")

      ! 2. Create a worker group by excluding the GC_ROOT.
      nw_ranks(1) = GC_ROOT
      call MPI_Group_excl(gc_group, 1, nw_ranks, wc_group, ierr)
      call check_mpi_error(ierr, "MPI_Group_excl")

      ! 3. Create a new communicator new communicator from an existing
      !    communicator using a specified group. Each MPI process must provide
      !    a group argument that is a subgroup of existing communicator.
      call MPI_Comm_create(MPI_COMM_WORLD, wc_group, comm_work, ierr)
      call check_mpi_error(ierr, "MPI_Comm_create")

      ! 4. Free the group. This operation is local. The handle group is set to
      !    MPI_GROUP_NULL by the call.  Any ongoing operation using this group
      !    will complete normally.
      call MPI_Group_free(gc_group, ierr)
      call check_mpi_error(ierr, "MPI_Group_free")
      call MPI_Group_free(wc_group, ierr)
      call check_mpi_error(ierr, "MPI_Group_free")

      !---- Sample buffer (all processes) -------------------------------------
      allocate(rnd_nums(QUANTUM,2), stat=ierr)
      if (ierr .ne. 0) then
         write(*,*) "Failed to allocate rnd_nums."
         call MPI_Abort(MPI_COMM_WORLD, 2, ierr)
      end if

      !========================================================================
      ! MASTER
      !========================================================================
      if (g_rank .eq. GC_ROOT) then
         call random_init(.true., .true.)
         call random_seed(size = rng_seed_len)
         allocate(rng_seed(rng_seed_len), stat = ierr)
         if (ierr .ne. 0) then
            write(*,*) "Failed to allocate rng_seed."
            call MPI_Abort(MPI_COMM_WORLD, 3, ierr)
         end if
         call random_seed(get = rng_seed)
         write(*,'(A,*(1X,I0))') "RNG seed size: ", rng_seed_len
         write(*,'(A,*(1X,I0))') "RNG seed value:", rng_seed
         deallocate(rng_seed)

         master_loop: do
            call MPI_Recv(r8_cargo, 1, MPI_DOUBLE_PRECISION, MPI_ANY_SOURCE,  &
                          MPI_ANY_TAG, MPI_COMM_WORLD, mstatus, ierr)
            call check_mpi_error(ierr, "MPI_Recv (master)")

            select case (mstatus%MPI_TAG)
            case (TAG_REQ)
               call random_number(rnd_nums)
               call MPI_Send(rnd_nums, 2*QUANTUM, MPI_DOUBLE_PRECISION,       &
                             mstatus%MPI_SOURCE, TAG_DSP, MPI_COMM_WORLD, ierr)
               call check_mpi_error(ierr, "MPI_Send (dispatch)")
            case (TAG_STP)
               mc_pi = r8_cargo
               exit master_loop
            case default
               write(*,'(A,I0)') "Master: unexpected message tag ",           &
                                 mstatus%MPI_TAG
               call MPI_Abort(MPI_COMM_WORLD, 4, ierr)
            end select
         end do master_loop

         write(*,'(A)')        "==== Final result ===="
         write(*,'(A,F20.16)') "PI:    ", mc_pi
         write(*,'(A,ES12.3)') "Error: ", abs(mc_pi - MATH_PI)

      !========================================================================
      ! WORKERS
      !========================================================================
      else
         call MPI_Comm_rank(comm_work, w_rank, ierr)
         call check_mpi_error(ierr, "MPI_Comm_rank (work)")

         call MPI_Comm_size(comm_work, w_npes, ierr)
         call check_mpi_error(ierr, "MPI_Comm_size (work)")

         r8_dummy  = 0.0_r8          ! initialized payload for TAG_REQ
         loc_nsamp = 0_i8
         loc_nhits = 0_i8
         niter     = 0_i8

         worker_loop: do
            ! Request the next batch.
            call MPI_Send(r8_dummy, 1, MPI_DOUBLE_PRECISION, GC_ROOT, TAG_REQ,&
                          MPI_COMM_WORLD, ierr)
            call check_mpi_error(ierr, "MPI_Send (request)")

            ! Recv the batch.
            call MPI_Recv(rnd_nums, 2*QUANTUM, MPI_DOUBLE_PRECISION, GC_ROOT, &
                          TAG_DSP, MPI_COMM_WORLD, mstatus, ierr)
            call check_mpi_error(ierr, "MPI_Recv (dispatch)")

            loc_nsamp = loc_nsamp + int(QUANTUM, kind=i8)

            ! Map [0,1) -> [-1,1) and count hits in this batch.
            rnd_nums = 2.0_r8 * rnd_nums - 1.0_r8
#if defined USE_COUNT_OP
            tbeg = MPI_Wtime()
            ! Using array reduction function.
            ! COUNT: Counts the number of .TRUE. elements in a logical MASK.
            ! https://gcc.gnu.org/onlinedocs/gfortran/COUNT.html (F2003+)
            loc_nhits = loc_nhits + count(rnd_nums(:,1)*rnd_nums(:,1)         &
                                        + rnd_nums(:,2)*rnd_nums(:,2)         &
                                        .lt. 1.0_r8)
            tend = MPI_Wtime()
#else
            tbeg = MPI_Wtime()
            ! Using a do loop.
            do i4_dummy = 1, QUANTUM
              loc_nhits = loc_nhits + check_hit(rnd_nums(i4_dummy,1),         &
                                                rnd_nums(i4_dummy,2))
            end do
            tend = MPI_Wtime()
#endif /* USE_COUNT_OP */
            ! Collective reductions over worker_comm (all workers participate).
            call MPI_Allreduce(loc_nsamp, gbl_nsamp, 1, MPI_INTEGER8, MPI_SUM,&
                               comm_work, ierr)
            call check_mpi_error(ierr, "MPI_Allreduce (nsamples)")

            call MPI_Allreduce(loc_nhits, gbl_nhits, 1, MPI_INTEGER8, MPI_SUM,&
                               comm_work, ierr)
            call check_mpi_error(ierr, "MPI_Allreduce (nhits)")

            mc_pi = 4.0_r8 * real(gbl_nhits, kind=r8) / real(gbl_nsamp, kind=r8)
            error = abs(mc_pi - MATH_PI)
            niter  = niter + 1_i8

            ! Gated progress line — only the worker-root prints.
            if (w_rank .eq. WC_ROOT .and. mod(niter, I_PRINT) .eq. 0_i8) then
#if defined USE_COUNT_OP
               write(*,'(A,ES12.3,A)')"Timing COUNT:   ", tend - tbeg, " s"
#else
               write(*,'(A,ES12.3,A)')"Timing DO LOOP: ", tend - tbeg, " s"
#endif /* USE_COUNT_OP */
               write(*,'(A,I12,X,A,I15,X,A,F20.16,X,A,ES12.3)')               &
               "Iteration:", niter, "Nsamples:", gbl_nsamp, "PI:", mc_pi,     &
               "Error:", error
            end if

            ! Termination test (identical on all workers because the
            ! decision uses collective results).
            if (error .le. ERRCTRL .or.                                       &
                gbl_nsamp .ge. SAMPLE_LIMIT - int(w_npes, kind=i8)            &
                                            * int(QUANTUM, kind=i8)) then
               exit worker_loop
            end if
         end do worker_loop

         if (w_rank .eq. WC_ROOT) then
            call MPI_Send(mc_pi, 1, MPI_DOUBLE_PRECISION, GC_ROOT, TAG_STP,   &
                          MPI_COMM_WORLD, ierr)
            call check_mpi_error(ierr, "MPI_Send (stop)")
         end if
      end if

      ! Mark the worker communicator for deallocation.
      if (comm_work .ne. MPI_COMM_NULL) then
         call MPI_Comm_free(comm_work, ierr)
         call check_mpi_error(ierr, "MPI_Comm_free")
      end if

      deallocate(rnd_nums)
      call MPI_Finalize(ierr)

      contains
#if !defined USE_COUNT_OP
      !------------------------------------------------------------------------
      ! Returns 1 if (x, y) lies strictly inside the unit circle, else 0.
      !------------------------------------------------------------------------
      pure function check_hit(x, y) result(res)
      real(kind=r8),    intent(in) :: x, y
      integer(kind=i8)             :: res
      ! MERGE: select values from two arrays according to a logical mask.
      ! https://gcc.gnu.org/onlinedocs/gfortran/MERGE.html (F90+)
      res = merge(1_i8, 0_i8, x*x + y*y .lt. 1.0_r8)
      end function check_hit
#endif /* USE_COUNT_OP */

      !------------------------------------------------------------------------
      ! Abort with a clear message if an MPI call returned an error code.
      !------------------------------------------------------------------------
      subroutine check_mpi_error(ierr, msg)
      integer(kind=i4), intent(in) :: ierr
      character(*),     intent(in) :: msg
      integer(kind=i4) :: abort_ierr
      if (ierr .ne. MPI_SUCCESS) then
         write(*,'(A,A,A,I0)') "MPI error in ", trim(msg), ": ", ierr
         call MPI_Abort(MPI_COMM_WORLD, ierr, abort_ierr)
         error stop 1
      end if
      end subroutine check_mpi_error

      end program main
