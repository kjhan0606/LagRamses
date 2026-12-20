program g434_children
  use amr_parameters
  use hydro_parameters
  use ieee_arithmetic
  implicit none
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,nvar)::uin
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,ndim)::gravin
  real(dp),dimension(nvector,2,0:3,0:3,nvar,ndim)::uouter
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,nvar,ndim)::flux
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,2,ndim)::tmp
  real(dp)::dt,dx,q(5),h(3),balance(5),net(5),work(5),before(5),scale(5),resid,maxres
  real(dp)::cube(-2:3,-2:3,-2:3,21),parent(nvector,0:6,nvar),child(nvector,8,nvar)
  real(dp),allocatable::u(:,:,:,:),next(:,:,:,:),g(:,:,:,:)
  integer::f,steps,method,pad,step,i,j,k,x,y,z,a,b,c,id,ios,mode,hi
  if(nvar/=18.or.ndim/=3.or.iu1/=-1.or.iu2/=4)error stop 'layout'
  gamma=5.d0/3.d0
  smallr=1.d-10
  smallc=1.d-10
  scheme='muscl'
  pressure_fix=.false.
  dx=1.d0/4096
  uouter=0.d0
  uin=0.d0
  gravin=0.d0
  interpol_type=0
  interpol_var=0
  open(20,file='stencil.dat',status='old',action='read')
  do k=-2,3
     do j=-2,3
        do i=-2,3
           read(20,*)cube(i,j,k,:)
           ! Verify that the native refinement path copies the parent exactly.
           parent=0.d0
           parent(1,0,:)=cube(i,j,k,:18)
           call interpol_hydro(parent,child,1)
           if(any(child(1,:,:)/=spread(cube(i,j,k,:18),1,8)))error stop 'prolongation'
        enddo
     enddo
  enddo
  close(20)
  open(21,file='cases.txt',action='read',status='old')
  open(22,file='states.bin',access='stream',form='unformatted',status='new')
  open(23,file='budgets.txt',status='new')
  do
     read(21,*,iostat=ios)id,f,method,mode
     if(ios<0)exit
     if(ios/=0.or..not.any(f==[1,2,4,8]).or.method<1.or.method>4.or.mode<0.or.mode>1)error stop 'bad case'
     steps=f
     dx=1.d0/(4096*f)
     dt=.085d0/steps
     riemann='hllc'
     slope_type=1
     if(method==1)slope_type=2
     if(method>=3)riemann='llf'
     if(method==4)slope_type=9
     ! Odd width needs one extra cell at f=1 to form a complete oct.
     hi=max(1,f-1)
     pad=2*steps
     allocate(u(-pad:hi+pad,-pad:hi+pad,-pad:hi+pad,nvar))
     allocate(next(-pad:hi+pad,-pad:hi+pad,-pad:hi+pad,nvar))
     allocate(g(-pad:hi+pad,-pad:hi+pad,-pad:hi+pad,3))
     do k=-pad,hi+pad
        do j=-pad,hi+pad
           do i=-pad,hi+pad
              a=(i+pad)/f-2
              b=(j+pad)/f-2
              c=(k+pad)/f-2
              u(i,j,k,:)=cube(a,b,c,:18)
              g(i,j,k,:)=mode*cube(a,b,c,19:21)
           enddo
        enddo
     enddo
     maxres=0.d0
     do step=1,steps
        pad=pad-2
        net=0.d0
        work=0.d0
        balance=0.d0
        scale=0.d0
        do k=-pad,hi+pad,2
           do j=-pad,hi+pad,2
              do i=-pad,hi+pad,2
                 uin(1,:,:,:,:)=u(i-2:i+3,j-2:j+3,k-2:k+3,:)
                 gravin(1,:,:,:,:)=g(i-2:i+3,j-2:j+3,k-2:k+3,:)
                 call unsplit(uin,gravin,flux,tmp,dx,dx,dx,dt,1,uouter)
                 do z=1,2
                    do y=1,2
                       do x=1,2
                          a=i+x-1
                          b=j+y-1
                          c=k+z-1
                          before=u(a,b,c,1:5)
                          next(a,b,c,:)=u(a,b,c,:)+(flux(1,x,y,z,:,1)-flux(1,x+1,y,z,:,1)) &
                              +(flux(1,x,y,z,:,2)-flux(1,x,y+1,z,:,2)) &
                              +(flux(1,x,y,z,:,3)-flux(1,x,y,z+1,:,3))
                          q=next(a,b,c,1:5)
                          if(.not.all(ieee_is_finite(q)).or.q(1)<=0.d0)error stop 'invalid state'
                          ! Both kicks use the stored field. First source mass is the old
                          ! mass, second is transported. Preserve the thermal energy.
                          h=.5d0*dt*(before(1)+q(1))*g(a,b,c,:)
                          next(a,b,c,5)=q(5)+dot_product(q(2:4)+.5d0*h,h)/q(1)
                          next(a,b,c,2:4)=q(2:4)+h
                          if(min(a,b,c)<0.or.max(a,b,c)>=f)cycle
                          if(a==0)net=net+flux(1,x,y,z,:5,1)
                          if(b==0)net=net+flux(1,x,y,z,:5,2)
                          if(c==0)net=net+flux(1,x,y,z,:5,3)
                          if(a==f-1)net=net-flux(1,x+1,y,z,:5,1)
                          if(b==f-1)net=net-flux(1,x,y+1,z,:5,2)
                          if(c==f-1)net=net-flux(1,x,y,z+1,:5,3)
                          work=work+(next(a,b,c,:5)-q)
                          balance=balance+(next(a,b,c,:5)-before)
                          scale=scale+abs(before)
                       enddo
                    enddo
                 enddo
              enddo
           enddo
        enddo
        resid=maxval(abs(balance-net-work)/max(scale,1.d-30))
        if(.not.ieee_is_finite(resid).or.resid>1.d-11)error stop 'budget'
        maxres=max(maxres,resid)
        u(-pad:hi+pad,-pad:hi+pad,-pad:hi+pad,:)=next(-pad:hi+pad,-pad:hi+pad,-pad:hi+pad,:)
        do k=-pad,hi+pad
           do j=-pad,hi+pad
              do i=-pad,hi+pad
                 q=u(i,j,k,1:5)
                 if(.not.all(ieee_is_finite(q)).or.q(5)<=.5d0*sum(q(2:4)**2)/q(1))error stop 'thermal'
              enddo
           enddo
        enddo
     enddo
     write(22)u(0:f-1,0:f-1,0:f-1,:5)
     write(23,*)id,maxres
     deallocate(u,next,g)
  enddo
  close(21)
  close(22)
  close(23)
end program
