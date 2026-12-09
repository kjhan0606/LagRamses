program test_sidm_angular_precision
  implicit none
  integer,parameter::ne=11,nu=12
  integer::i,j
  real(kind(1d0))::eps(ne),u(nu),cosine
  external sidm_sample_rutherford_cosine
  eps=(/2d-300,2d-3,2d-1,2d0,2d4,1.8107623241922504d8, &
        1.8107623241922500d10,1.8107623241922502d12,2d16,2d20,2d300/)
  u=(/0d0,1d-300,1d-12,0.001d0,0.01d0,0.1d0, &
       0.25d0,0.5d0,0.75d0,0.9d0,0.999d0,1d0/)
  do i=1,ne
     do j=1,nu
        call sidm_sample_rutherford_cosine(u(j),eps(i),cosine)
        write(*,'(I0,1X,I0,3(1X,ES26.17E3))') i,j,eps(i),u(j),cosine
     end do
  end do
end program test_sidm_angular_precision
