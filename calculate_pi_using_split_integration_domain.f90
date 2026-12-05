      ! Calculate the value of pi using 
      ! \int_0^1 \frac{1}{1+x^2} dx = \frac{\pi}{4}
      program main
      use mpi_f08
      implicit none
      real(8), parameter :: MATH_PI = 4.0*atan(1.0D0)
      real(8), parameter :: a = 0
      real(8), parameter :: b = 1
      real(8) :: h, l_a, l_b, l_pi, g_pi
      real(8) :: tbeg, tend, tuse 
      integer :: i, n, rank, nprocs, ierr

      tuse = 0.0D0
      tbeg = mpi_wtime()
      call mpi_init(ierr)
      call mpi_comm_size(MPI_COMM_WORLD, nprocs, ierr)
      call mpi_comm_rank(MPI_COMM_WORLD, rank, ierr)
      tend = mpi_wtime()
      tuse = tuse + (tend - tbeg)
        
      if (rank .eq. 0) then
          ! Get the number of intervals to be used for sub-domain.
          call parse_args(n)
          ! n cannot be non-positive.
          if (n .le. 0) call mpi_abort(MPI_COMM_WORLD, ierr)
      end if

      tbeg = mpi_wtime()
      ! Broadcast the value of n from rank 0.
      call mpi_bcast(n, 1, MPI_INT, 0, MPI_COMM_WORLD, ierr)
      tend = mpi_wtime()
      tuse = tuse + (tend - tbeg)
 
      ! Each process gets to evaluate a partition
      h = (b - a)/ nprocs
      l_a = rank * h
      l_b = (rank + 1) * h
      
      ! Trapezoidal rule.
      ! For a domain partitioned by N+1 equally spaced points
      ! Let Δx=(b−a)/N and x_k = a + k Δx for k=0,1,…,N. 
      ! The approximation to the integral becomes
      ! The approximation to the integral becomes
      ! Δx ( 1/2.f(x0)+1/2.f(xN) + ∑_{k=1}^{N−1} f(xk)).

      ! Uniforn grid step nprocs
      h = (l_b - l_a)/n
      
      l_pi = 0.5D0 * (f(l_a) + f(l_b))
      do i = 1, n-1
         l_pi = l_pi + f(l_a + i * h)
      end do
      l_pi = l_pi * h

      tbeg = mpi_wtime()
      call mpi_reduce(l_pi, g_pi, 1, MPI_DOUBLE_PRECISION, MPI_SUM, 0,&
                      MPI_COMM_WORLD)
      tend = mpi_wtime()
      tuse = tuse + (tend - tbeg)

      ! We calculated PI/4.0 -- multiply the result by 4.0
      g_pi = 4.0D0 * g_pi
      
      if (rank .eq. 0) then
         write(*,*) "Value of pi = ", g_pi
         write(*,*) "Value of PI = ", MATH_PI
         write(*,*) "Error = ", g_pi - MATH_PI
         write(*,*) "Elapsed time: ", tuse, " s"
      end if
      
      call mpi_finalize(ierr)
      
      contains 
      pure elemental real(8) function f(x)
      implicit none
      real(8), intent(in) :: x
      f = 1.0D0/(1.0D0 + x*x)
      end function f
      
      subroutine parse_args(n)
      integer, intent(out) :: n
      character(len=32) :: arg
      integer :: k, ios, st
      n = 32                                     ! defaults
      if (command_argument_count() .eq. 0) return
      if (command_argument_count() .ne. 1) then
         print *, "Usage: mpirun --map-by :OVERSUBSCRIBE -np P ./mvp nrows ncols"
         n = 0
         return
      end if
      
      call get_command_argument(1, arg, status=st)
      read(arg, *, iostat=ios) n
      if (st .ne. 0 .or. ios .ne. 0 .or. n .le. 0) then
         print *, "Invalid argument: ", trim(arg), &
                  " (expected a positive integer)"
         n = 0
         return
      end if
      end subroutine parse_args
      end program main

