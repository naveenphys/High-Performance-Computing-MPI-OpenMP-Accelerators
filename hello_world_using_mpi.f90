      program main
      use mpi_f08
      implicit none
      integer :: ierr, rank, size


      CALL MPI_INIT(ierr)

      CALL MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
      CALL MPI_COMM_SIZE(MPI_COMM_WORLD, size, ierr)

      WRITE(*,*)"Rank: ", rank, "/", size
      CALL MPI_FINALIZE(ierr)

      WRITE(*,*)"After finalize"
      WRITE(*,*)"Rank: ", rank, "/", size
      end program main
