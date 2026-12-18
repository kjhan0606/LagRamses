    ! Fourth-kind Chebyshev residual on [0,2] for the diagonally scaled
    ! negative Laplacian. Degree 1 is exactly the damped Jacobi baseline.
    block
      real(dp),allocatable :: delta(:)
      integer :: j
      allocate(delta(mesh%n))
      delta=0d0
      do j=1,TEST_DEGREE
         call composite_apply(mesh,z,pc%lap,ierr,exchange)
         if(ierr/=0)return
         delta=((2*j-3)*delta+2d0*(2*j-1)*((v+pc%lap)/diagonal))/(2*j+1)
         z=z+delta
      enddo
    end block
