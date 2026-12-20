! Two manufactured cold states in a single oct. No cosmological evolution.
program check_work
  use amr_commons
  use hydro_commons
  use poisson_commons,only:f
#include "amr_index.h"
  implicit none
  integer::i,j,n
  ncpu=16;myid=1;levelmin=8;nlevelmax=8;ncoarse=1;amr_block_size=8
  nstep_coarse=0;dtnew(8)=1d0;boxlen=1d0
  poisson=.true.;pressure_fix=.false.;use_mond=.true.;rar_birth_cut=.5d0
  n=65
  allocate(active(8),xg(1,3),numbtot(1,8),son(n),uold(n,18),unew(n,18),f(n,3))
  allocate(active(8)%igrid(1))
  active(8)%igrid=1;active(8)%ngrid=1;numbtot=1
  xg=.5d0
  uold=0;uold(:,1)=1;uold(:,5)=4;unew=uold
  f=0;f(:,1)=2;son=1
  i=ICELL_OF(1,1)
  j=ICELL_OF(1,2)
  son(i)=0;son(j)=0
  uold(i,2)=2;unew(i,2)=1;unew(i,5)=.375d0
  unew(j,18)=1;unew(j,2)=1;unew(j,5)=.625d0
  call set_uold(8)
  if(any(uold([i,j],2)/=2d0))error stop 91
  if(any(uold([i,j],5)/=[1.875d0,2.125d0]))error stop 92
  print *, "NATIVE_VALUES_UNCHANGED"
end program
