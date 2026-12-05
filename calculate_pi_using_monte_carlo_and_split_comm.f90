      ! In this program, each worker asks
      program test
      use mpi_f08
      implicit none
      integer, parameter :: MASTER = 0
      integer, parameter :: BATCH_SIZE = 1024
      integer, parameter :: TAG_REQ = 200 ! Tag for request.
      integer, parameter :: TAG_DSP = 201 ! Tag for dispatch
      integer, parameter :: TAG_STP = 202 ! Tag for stop.
      real(8) :: x, y, theta
      real(8), allocatable, asynchronous, dimension(:) :: rsamples
      integer :: rank, nprocs, ierr, color, res, dst, tag, ranks(1)
      integer, allocatable, asynchronous, dimension(:) :: seed
      integer :: rsize, n_hits, nsamples_l, nsamples_g, n_req
      type(mpi_status) :: mstatus
      type(mpi_group) :: world_grp, work_group
      type(mpi_comm) :: work_comm

      call mpi_init()
      call mpi_comm_rank(MPI_COMM_WORLD, rank, ierr);
      call mpi_comm_size(MPI_COMM_WORLD, nprocs, ierr);

      call mpi_group(MPI_COMM_WORLD, world_group, ierr)
      ranks(1) = 0
      call mpi_group_excl(world_group, 1, ranks, work_group, ierr)
      call mpi_comm_create(work_comm, work_group, work_comm, ierr) 
      ! Every rank allocates memory for random sample.
      allocate(rsamples(2*BATCH_SIZE), stat=ierr)

      if (rank .eq. MASTER) then
        ! Initializing the random number generator.
        call random_init(.true., .true.)
        call random_seed(size = rsize)
        allocate(seed(rsize))
        call random_seed(get = seed)
        write (*, *) "Random number generator seed: ", seed
        deallocate(seed, stat = ierr)
        ! Post a request.
100     call mpi_recv(res, 1, MPI_DOUBLE_PRECISION, MPI_ANY_SOURCE, &
                      MPI_ANY_TAG, MPI_COMM_WORLD, mstatus, ierr)
        tag = mstatus%MPI_TAG
        if (tag .eq. TAG_REQ) then
           call random_number(rsamples)
           dst = mstatus%MPI_SOURCE
           write(*,*) "Rank 0: Got REQ from rank: ", dst
           call mpi_send(rsamples, 2*BATCH_SIZE, MPI_DOUBLE_PRECISION, &
                         dst, TAG_DSP, MPI_COMM_WORLD, ierr)
           goto 100
        end if
      else
           nsamples_g = 0
           nsamples_l = 0
           n_hits = 0
           ! Post a send.
200        call mpi_send(res, 1, MPI_DOUBLE_PRECISION, MASTER, TAG_REQ, &
                         MPI_COMM_WORLD, ierr)
           ! Recieve data.
           call mpi_recv(rsamples, 2*BATCH_SIZE, MPI_DOUBLE_PRECISION, &
                         MASTER, TAG_DSP, MPI_COMM_WORLD, mstatus, ierr)
           nsamples_l = nsamples_l + BATCH_SIZE
           write(*,*) "Rank ", rank, ": Got DSP from rank: ", 0
           ! Use the samples.
           do rsize = 1, BATCH_SIZE
              ! -1 < cos(theta) < 1, random number is [0,1]
              theta = acos(2.0D0 * rsamples(2*rsize)-1.0D0) 
              x = rsamples(2*rsize - 1) * cos(theta)
              y = rsamples(2*rsize - 1) * sin(theta)
              n_hits = n_hits + check_hit(x,y)
           end do
           goto 200
      end if

      ! Free the memory.
      deallocate(rsamples, stat=ierr)
      call mpi_finalize(ierr)

      contains
      
      pure function check_hit(x, y) result(res)
      implicit none
      integer :: res
      real(8), intent(in) :: x, y
      res = 0
      if (x*x + y*y .lt. 1.0D0) res = 1
      return
      end function check_hit
      end program


