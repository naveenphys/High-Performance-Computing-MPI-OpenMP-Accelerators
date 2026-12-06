!=======================================================================
! Program:  main
! Purpose:  Minimal MPI "hello, world": every rank prints its rank and
!           the total number of ranks.  Also demonstrates that the
!           values returned by MPI_Comm_rank / MPI_Comm_size are still
!           valid after MPI_Finalize — MPI_Finalize does not touch the
!           caller's variables.
!
! Communication
! -------------
!   MPI_Init, MPI_Comm_rank, MPI_Comm_size, MPI_Finalize.
!   No point-to-point or collective traffic beyond the runtime's own
!   start-up / tear-down handshake.
!
! Output
! ------
!   "Rank: <rank>/<npes>"      once per rank, before MPI_Finalize.
!   "After finalize"           once per rank, after MPI_Finalize.
!   "Rank: <rank>/<npes>"      once per rank, after MPI_Finalize.
!
! Build / run
! -----------
!   mpif90 -std=f2008 -O2 hello_world_using_mpi.f90 -o hello
!   mpirun -np <P> ./hello
!
! Caveats
! -------
!   * The two writes after MPI_Finalize are legal — rank and npes are
!     ordinary local integers and MPI_Finalize leaves them untouched —
!     but they run outside any MPI activity and would not be
!     guaranteed to have ordered output interleaved with other ranks.
!   * MPI_Finalize(ierr) is the one call whose ierr is not checked;
!     an error there is unrecoverable.
!=======================================================================
      program main
      use mpi_f08
      use, intrinsic :: iso_fortran_env, only: i4 => int32
      implicit none

      !---- MPI error code -------------------------------------------------
      ! Returned by every MPI call; checked with check_mpi_error.
      integer(kind=i4) :: ierr

      !---- MPI process identification -------------------------------------
      ! This rank in MPI_COMM_WORLD.
      integer(kind=i4) :: rank
      ! Size of MPI_COMM_WORLD.
      integer(kind=i4) :: npes

      !====================================================================
      ! Initialization
      !====================================================================
      call MPI_Init(ierr)
      call check_mpi_error(ierr, "MPI_Init")

      call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
      call check_mpi_error(ierr, "MPI_Comm_rank")

      call MPI_Comm_size(MPI_COMM_WORLD, npes, ierr)
      call check_mpi_error(ierr, "MPI_Comm_size")

      write(*,'(A,I0,A,I0)') "Rank: ", rank, "/", npes

      !====================================================================
      ! Teardown
      !====================================================================
      call MPI_Finalize(ierr)

      ! rank and npes are still valid here: MPI_Finalize does not modify
      ! the caller's variables.  These writes therefore print the same
      ! values as the line above.  They execute outside any MPI activity.
      write(*,'(A)') "After finalize"
      write(*,'(A,I0,A,I0)') "Rank: ", rank, "/", npes

      contains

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
