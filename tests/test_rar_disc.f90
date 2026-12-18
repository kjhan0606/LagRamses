module amr_commons
  use amr_parameters
  implicit none
  type grid
     integer :: igrid(1)=[1]
  end type
  type(grid) :: active(MAXLEVEL)
  integer :: flag1(9),ncoarse=1
  real(dp) :: xg(1,3)
  logical :: init
end module
module hydro_commons
end module
module pm_commons
  integer :: headp(1),nextp(1),ptypep(1),PTYPE_SINK=1
  real(8) :: xp(1,3)
end module
module cooling_module
end module
subroutine poisson_refine(idx,ok,n,l)
  implicit none
  integer :: idx(*),n,l
  logical :: ok(*)
  ok(1)=idx(1)==9
end subroutine
subroutine geometry_refine()
  error stop 'unexpected geometry cut'
end subroutine

program disc
  use amr_commons
  implicit none
  real(dp) :: xc(8,3),skip(3),dx,axis(3),u(3),v(3),p(3),theta,box
  integer :: i,j,k,l,n,counts(22),orient
  if(.not.rar_disc_valid())error stop 1
  levelmin=8
  nlevelmax=22
  cosmo=.true.
  hydro=.true.
  poisson=.true.
  amr_block_size=1
  h0=67.36_dp
  boxlen_ini=100._dp
  box=1000._dp*boxlen_ini/(h0/100._dp)
  rar_disc_center=0.5_dp
  rar_disc_radius_kpc=21._dp
  rar_disc_halfheight_kpc=0.4_dp
  rar_disc_start_a=0.9_dp
  if(rar_disc_valid())error stop 2
  rar_disc_level=22
  if(rar_disc_valid())error stop 3
  rar_disc_normal=[0,0,1]
  if(.not.rar_disc_valid())error stop 4
  ic_refmap_fixed=.true.
  if(rar_disc_valid())error stop 5
  ic_refmap_fixed=.false.
  skip=0._dp
  dx=0.5_dp**14
  xg=0.5_dp+dx
  do i=1,8
     do j=1,3
        xc(i,j)=merge(0.5_dp,-0.5_dp,btest(i-1,j-1))*dx
     enddo
  enddo
  flag1=0
  m_refine_eff=8._dp
  init=.true.
  aexp=1._dp
  call check(14,1,1)
  if(flag1(9)/=1)error stop 6
  init=.false.
  aexp=0.89_dp
  call check(14,0,1)
  aexp=0.9_dp
  call check(22,0,1)
  call check(14,4,5)
  call check(14,0,5)
  if(any(flag1(2:5)/=1))error stop 7
  rar_disc_center=[0.999999_dp,0.000001_dp,0.5_dp]
  do orient=1,2
     if(orient==2)rar_disc_normal=[2,3,6]/7._dp
     axis=rar_disc_normal
     u=[axis(3),0._dp,-axis(1)]
     u=u/sqrt(sum(u*u))
     v=[axis(2)*u(3),axis(3)*u(1)-axis(1)*u(3),-axis(2)*u(1)]
     do i=0,719
        theta=acos(-1._dp)*i/360
        do j=-1,1
           do k=0,21
              p=modulo(rar_disc_center+(k*(u*cos(theta)+v*sin(theta))+j*0.4_dp*axis)/box,1._dp)
              do l=8,21
                 dx=0.5_dp**l
                 if(.not.rar_disc_intersects((floor(p/dx)+0.5_dp)*dx,dx,box))error stop 8
              enddo
           enddo
        enddo
     enddo
     counts=0
     call visit([0.5_dp,0.5_dp,0.5_dp],0)
     print *, 'orientation, new octs L14->21, L14->22',orient,sum(counts(14:20)),sum(counts(14:21))
     if(counts(21)<=0)error stop 9
  enddo
  print *, 'PASS disc flags, periodic coverage and tilted hierarchy'
contains
  subroutine check(level,added,total)
    integer :: level,added,total
    call sub_userflag_fine(level,skip,1._dp,xc,1,1,n)
    if(n/=added.or.sum(flag1)/=total)error stop 10
  end subroutine
  recursive subroutine visit(center,level)
    real(dp) :: center(3),width,child(3)
    integer :: level,m,d
    width=0.5_dp**level
    if(.not.rar_disc_intersects(center,width,box))return
    if(level>0)counts(level)=counts(level)+1
    if(level==21)return
    do m=0,7
       do d=1,3
          child(d)=center(d)+merge(0.25_dp,-0.25_dp,btest(m,d-1))*width
       enddo
       call visit(child,level+1)
    enddo
  end subroutine
end program
