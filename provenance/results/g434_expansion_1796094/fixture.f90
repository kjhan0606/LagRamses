! Two manufactured cold states in a single oct. No cosmological evolution.
program check_work
#ifdef EXPANSION_MASK_TEST
  use expansion_mask,only:expansion_score,ncenter,centers,sample_step
#endif
  use amr_commons
  use hydro_commons
  use poisson_commons,only:f
#include "amr_index.h"
  implicit none
  integer::i,j,n,hits,added,previous
#ifdef EXPANSION_MASK_TEST
  logical::valid
  real(dp)::score
  integer::d,k,idx
#endif
  ncpu=16;myid=1;levelmin=8;nlevelmax=8;ncoarse=1;amr_block_size=8
  nstep_coarse=0;dtnew(8)=1d0;boxlen=1d0
  poisson=.true.;pressure_fix=.false.;use_mond=.true.;rar_birth_cut=.5d0
  n=65
  allocate(active(13),xg(1,3),numbtot(1,8),son(n),uold(n,18),unew(n,18),f(n,3))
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
  nlevelmax=13
  allocate(active(12)%igrid(1),flag1(n))
  active(12)%igrid=1;active(12)%ngrid=1
  xg(1,:)=[1921,2037,1915]/4096d0
  flag1=0;flag1(i)=1
  call mark_patch(hits,added,previous)
  if(hits/=8.or.added/=7.or.previous/=1.or.sum(flag1)/=8)error stop 93
  call mark_patch(hits,added,previous)
  if(hits/=8.or.added/=0.or.previous/=1)error stop 94
  flag1=0;xg(1,1)=1923/4096d0
  call mark_patch(hits,added,previous)
  if(hits/=4.or.added/=4.or.previous/=-1.or.sum(flag1)/=4)error stop 95
  xg=.5d0
  call mark_patch(hits,added,previous)
  if(hits/=0.or.added/=0.or.previous/=-1.or.sum(flag1)/=4)error stop 96
  xg(1,:)=[3841,4073,3829]/8192d0
  allocate(active(13)%igrid(1))
  active(13)%igrid=1;active(13)%ngrid=1;son=0;aexp=1d0
  call patch_observe(13)
  print *, "PATCH_FLAGS_VERIFIED"
#ifdef EXPANSION_MASK_TEST
  allocate(nbor(1,6))
  nbor=64;son=0;son(64)=2
  uold=0;uold(:,1)=1;uold(:,5)=1
  ! Child 1 has a positive increment of four across each face.
  do d=1,3
     k=2**(d-1)+1
     idx=ICELL_OF(1,k)
     uold(idx,d+1)=4
     idx=ICELL_OF(2,k)
     uold(idx,d+1)=-4
  enddo
  call expansion_score(1,1,valid,score)
  if(.not.valid.or.abs(score-2.d0)>1.d-12)error stop 101
  ! Change one face to a compression and limit one of the other two.
  uold(ICELL_OF(2,2),2)=4
  uold(ICELL_OF(1,3),3)=1
  call expansion_score(1,1,valid,score)
  if(.not.valid.or.abs(score-17.d0/24)>1.d-12)error stop 102
  son(ICELL_OF(2,2))=1
  call expansion_score(1,1,valid,score)
  if(valid)error stop 103
  son=0
  call expansion_score(1,1,valid,score)
  if(valid)error stop 104
  son(64)=2;uold=0;uold(:,1)=1;uold(:,5)=1
  do d=1,3
     k=8-2**(d-1)
     uold(ICELL_OF(1,k),d+1)=-4
     uold(ICELL_OF(2,k),d+1)=4
  enddo
  call expansion_score(1,8,valid,score)
  if(.not.valid.or.abs(score-2.d0)>1.d-12)error stop 105
  sample_step=nstep_coarse
  ncenter=0;flag1=0
  call mark_union(hits,added,previous)
  if(hits/=0.or.added/=0)error stop 106
  ncenter=2;centers(:,1)=4095;centers(:,2)=0
  xg=1.d0/4096;flag1(i)=1
  call mark_union(hits,added,previous)
  if(hits/=8.or.added/=7.or.previous/=-1)error stop 107
  ncenter=1;centers(:,1)=4095;flag1=0
  call mark_union(hits,added,previous)
  if(hits/=8.or.added/=8)error stop 108
  print *, "EXPANSION_MASK_VERIFIED"
#endif
end program
