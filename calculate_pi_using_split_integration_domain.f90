!=======================================================================
! Program:  main
! Purpose:  Estimate PI by numerical integration of
!
!               \int_0^1 \frac{1}{1+x^2} dx = \frac{\pi}{4}
!
!           using the composite trapezoidal rule, parallelised with
!           MPI by domain decomposition over MPI_COMM_WORLD.
!
! Method
! ------
!   The interval [gbl_a, gbl_b] = [0, 1] is split into g_npes equal
!   sub-intervals, one per rank:
!
!       h_part = (gbl_b - gbl_a) / g_npes
!       loc_a  = gbl_a + g_rank * h_part
!       loc_b  = loc_a + h_part
!
!   The command-line argument n is the TOTAL number of trapezoid
!   intervals over [gbl_a, gbl_b].  It is subdivided evenly among the
!   ranks:
!
!       m = n / g_npes      (n MUST be a multiple of g_npes)
!
!   Each rank then evaluates the composite trapezoidal rule on its
!   own sub-domain with m intervals:
!
!       h_step = (loc_b - loc_a) / m           ! == (gbl_b-gbl_a)/n
!       subsm  = h_step * ( 1/2 f(loc_a) + 1/2 f(loc_b)
!                           + sum_{i=1}^{m-1} f(loc_a + i*h_step) )
!
!   Adjacent sub-domains share their boundary point, so the two
!   half-weights contributed by neighbouring ranks sum to a full
!   weight, and MPI_Reduce(MPI_SUM) yields exactly the composite
!   trapezoid over [gbl_a, gbl_b] with n intervals.
!
!   Per-rank sub-domain sums (subsm) are combined with
!   MPI_Reduce(MPI_SUM) onto rank 0, and the final result is
!   multiplied by 4 to yield PI.
!
! Invariance
! ----------
!   For a FIXED n, the result is independent of g_npes: h_step is the
!   same global step for every rank count, and the boundary half-
!   weights telescope into interior full weights under the reduction.
!   Choosing a larger n (only) refines the trapezoid approximation.
!
! Naming
! ------
!   subsm  — composite trapezoidal sum over this rank's sub-domain.
!   gblsm  — global sum assembled on rank 0; valid on rank 0 only.
!            The gbl prefix mirrors the existing gbl_a / gbl_b.
!
! Communication
! -------------
!   | Operation          | Direction          | Payload                       |
!   |--------------------|--------------------|-------------------------------|
!   | MPI_Bcast          | rank 0 -> all      | n (MPI_INTEGER)               |
!   | MPI_Reduce(MPI_SUM)| all -> rank 0      | subsm (MPI_DOUBLE_PRECISION)  |
!
!   MPI_Bcast distributes the command-line value n (read only by
!   rank 0) to every rank.
!
! Input
! -----
!   Command line:  <n>
!       n  — TOTAL number of intervals over [gbl_a, gbl_b]
!            (positive integer, multiple of the number of ranks).
!            If omitted, n defaults to 32*g_npes, i.e. 32 intervals
!            per rank.  Read on rank 0 and broadcast.
!
! Output (rank 0 only)
! --------------------
!   Calculated value of PI = <gblsm*4>
!   Computed value of PI   = <MATH_PI>
!   Error                  = |gblsm*4 - MATH_PI|
!   Elapsed time           = <tuse> s
!
!   "Elapsed time" is the wall-clock interval measured on rank 0
!   from immediately before MPI_Bcast to immediately after
!   MPI_Reduce; it therefore covers the whole distributed
!   computation (broadcast + local integration + reduction).  If
!   only the MPI calls are to be timed, insert a second
!   MPI_Wtime() immediately after the broadcast.
!
! Build / run
! -----------
!   mpif90 -std=f2008 -O2 calculate_pi_using_split_integration_domain.f90 \
!          -o calc_pi
!   mpirun -np <P> ./calc_pi <n>
!
! Caveats
! -------
!   * MPI_INTEGER is used for an integer(kind=i4) variable n.  On
!     every current MPI implementation the default integer is i4,
!     so this is portable in practice; MPI_INTEGER4 / MPI_INT32_T
!     would be strictly correct if that changes.
!   * gblsm is only defined on rank 0 after MPI_Reduce; it must
!     not be read on other ranks.
!=======================================================================
      program main
      use mpi_f08
      use, intrinsic :: iso_fortran_env, only: r8 => real64, &
                                               i4 => int32
      implicit none

      !---- Mathematical constants ---------------------------------------
      real(kind=r8), parameter :: MATH_PI = 4.0_r8 * atan(1.0_r8)

      !---- Tunable parameters -------------------------------------------
      real(kind=r8), parameter :: gbl_a = 0.0_r8
      real(kind=r8), parameter :: gbl_b = 1.0_r8

      !---- Locals -------------------------------------------------------
      real(kind=r8)    :: h_part ! Width of each rank's sub-domain.
      real(kind=r8)    :: h_step ! Step size within each sub-domain.
      real(kind=r8)    :: loc_a  ! Left end of this rank's sub-domain.
      real(kind=r8)    :: loc_b  ! Right end of this rank's sub-domain.
      real(kind=r8)    :: subsm  ! Sub-domain sum (local integral).
      real(kind=r8)    :: gblsm  ! Global sum (PI/4); valid on rank 0 only.
      real(kind=r8)    :: tbeg, tend, tuse  ! Timing scratch.
      integer(kind=i4) :: i, n, m, g_rank, g_npes, ierr, pstat

      tuse = 0.0_r8

      !====================================================================
      ! Initialization (all ranks)
      !====================================================================
      call MPI_Init(ierr)
      call check_mpi_error(ierr, "MPI_Init")
      call MPI_Comm_rank(MPI_COMM_WORLD, g_rank, ierr)
      call check_mpi_error(ierr, "MPI_Comm_rank")
      call MPI_Comm_size(MPI_COMM_WORLD, g_npes, ierr)
      call check_mpi_error(ierr, "MPI_Comm_size")

      if (g_rank .eq. 0) then
         ! n is the total number of intervals over [gbl_a, gbl_b].
         call parse_args(n, pstat)
         select case (pstat)
         case (0_i4)                 ! n supplied by the user
         case (1_i4)                 ! no argument: 32 intervals per rank
            n = 32_i4 * g_npes
         case default                ! parse error (message already printed)
            call MPI_Abort(MPI_COMM_WORLD, 1_i4, ierr)
         end select
         ! The uniform grid requires n to be a multiple of g_npes.
         if (mod(n, g_npes) .ne. 0) then
            write(*,'(A,I0,A,I0,A)') "Error: n = ", n, &
                 " must be a multiple of the number of ranks (", &
                 g_npes, ")."
            call MPI_Abort(MPI_COMM_WORLD, 2_i4, ierr)
         end if
      end if

      tbeg = MPI_Wtime()

      ! Broadcast the value of n from rank 0.
      call MPI_Bcast(n, 1_i4, MPI_INTEGER, 0_i4, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr, "MPI_Bcast")

      ! Each rank handles m = n/g_npes of the n intervals.
      m = n / g_npes

      h_part = (gbl_b - gbl_a) / real(g_npes, kind=r8)
      loc_a  = gbl_a + g_rank * h_part
      loc_b  = loc_a + h_part

      ! Composite trapezoidal rule on [loc_a, loc_b] with m intervals.
      ! h_step equals (gbl_b - gbl_a)/n, the global step, so the result
      ! does not depend on g_npes for a fixed n.
      h_step = (loc_b - loc_a) / real(m, kind=r8)

      subsm = 0.5_r8 * (f(loc_a) + f(loc_b))
      do i = 1_i4, m - 1_i4
         subsm = subsm + f(loc_a + real(i, kind=r8) * h_step)
      end do
      subsm = subsm * h_step

      ! Sum sub-domain results onto rank 0.
      call MPI_Reduce(subsm, gblsm, 1_i4, MPI_DOUBLE_PRECISION, MPI_SUM, &
                      0_i4, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr, "MPI_Reduce")

      tend = MPI_Wtime()
      tuse = tuse + (tend - tbeg)

      ! We calculated PI/4 — multiply by 4 (rank 0 only).
      if (g_rank .eq. 0) then
         gblsm = 4.0_r8 * gblsm
         write(*,*) "Intervals (global)     = ", n
         write(*,*) "Intervals per rank     = ", m
         write(*,*) "Calculated value of PI = ", gblsm
         write(*,*) "Computed value of PI   = ", MATH_PI
         write(*,*) "Error                  = ", abs(gblsm - MATH_PI)
         write(*,*) "Elapsed time           = ", tuse, " s"
      end if

      call MPI_Finalize(ierr)

      contains

      !--------------------------------------------------------------------
      ! Integrand: 1 / (1 + x^2).
      !--------------------------------------------------------------------
      pure elemental real(kind=r8) function f(x)
         real(kind=r8), intent(in) :: x
         f = 1.0_r8 / (1.0_r8 + x*x)
      end function f

      !--------------------------------------------------------------------
      ! Parse the command line.
      !   pstat = 0 : n_out holds the user-supplied positive value
      !   pstat = 1 : no argument supplied; caller chooses the default
      !   pstat = 2 : error; a message has been printed
      !--------------------------------------------------------------------
      subroutine parse_args(n_out, pstat)
         integer(kind=i4), intent(out) :: n_out
         integer(kind=i4), intent(out) :: pstat
         character(len=32) :: arg
         integer           :: ios, st

         n_out = 0_i4
         pstat = 1_i4                                  ! assume "not given"
         if (command_argument_count() .eq. 0) return

         if (command_argument_count() .ne. 1) then
            write(*,'(A)') "Usage: mpirun -np P ./calc_pi N"
            pstat = 2_i4
            return
         end if

         call get_command_argument(1, arg, status=st)
         read(arg, *, iostat=ios) n_out
         if (st .ne. 0 .or. ios .ne. 0 .or. n_out .le. 0) then
            write(*,'(A,A,A)') "Invalid argument: ", trim(arg), &
                               " (expected a positive integer)"
            n_out = 0_i4
            pstat = 2_i4
            return
         end if
         pstat = 0_i4                                  ! value supplied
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
