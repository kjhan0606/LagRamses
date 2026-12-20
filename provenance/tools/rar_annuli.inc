  ! Read one fixed comoving frame, moving at constant supercomoving velocity.
  ! Each entry is an integral, so mass changes are included in d(moment)/dt.
  subroutine rar_measure_annuli(stage)
    use hydro_parameters, only: gas_gamma=>gamma
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none
    integer,intent(in)::stage
    integer,parameter::nr=6,nterm=13
    real(dp),save::cfg(18)
    logical,save::loaded=.false.
    integer::i,j,k,ios,lu,info
    real(dp)::acc(nterm,nr),cen(3),normal(3),vel(3),pos(3),er(3),et(3)
    real(dp)::z,r,h,b,d,vp,vr,vz,p,rho,w,wz,wr,fr,fz,dm,vol,kin,g
    logical::present_file

    if(.not.loaded)then
       cfg=0d0
       if(myid==1)then
          inquire(file='rar_windows.in',exist=present_file)
          if(present_file)then
             open(newunit=lu,file='rar_windows.in',status='old',action='read',iostat=ios)
             if(ios/=0)call fail('cannot open annulus configuration')
             read(lu,*,iostat=ios)cfg
             close(lu)
             if(ios/=0.or..not.all(ieee_is_finite(cfg)))call fail('invalid annulus configuration')
             if(abs(norm2(cfg(8:10))-1d0)>1d-10)call fail('annulus normal must have unit length')
             if(any(cfg(11:18)<=0d0).or.any(cfg(14:18)<=cfg(13:17)).or.cfg(13)<=cfg(11)) &
                  call fail('invalid annulus sizes')
             if(hypot(cfg(18)+cfg(11),cfg(12))>=0.5d0*boxlen)call fail('annuli cross periodic half box')
          endif
       endif
#ifndef WITHOUTMPI
       if(ncpu>1)then
          call MPI_Bcast(cfg,size(cfg),MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,info)
          if(info/=MPI_SUCCESS)call fail('annulus configuration broadcast')
       endif
#endif
       loaded=.true.
    endif
    if(cfg(11)==0d0)return
    if(saved_time/=t.or.published_epoch/=nstep_coarse)call fail('annulus gravity time mismatch')
    cen=cfg(2:4)+(t-cfg(1))*cfg(5:7)
    normal=cfg(8:10)/norm2(cfg(8:10))
    b=cfg(11)
    h=cfg(12)
    acc=0d0
    associate(mesh=>qh_composite_mesh)
    do i=1,mesh%n
       pos=modulo(mesh%center(:,i)-cen+0.5d0*boxlen,boxlen)-0.5d0*boxlen
       z=dot_product(pos,normal)
       if(abs(z)>=h)cycle
       pos=pos-z*normal
       r=norm2(pos)
       if(r<=cfg(13)-b.or.r>=cfg(18)+b)cycle
       er=pos/r
       et=normal([2,3,1])*er([3,1,2])-normal([3,1,2])*er([2,3,1])
       k=mesh%cell(i)
       vol=mesh%volume(i)
       rho=uold(k,1)
       vel=uold(k,2:4)/rho
       kin=0.5d0*dot_product(uold(k,2:4),vel)
       p=(gas_gamma-1d0)*(uold(k,5)-kin)
       vel=vel-cfg(5:7)
       vr=dot_product(vel,er)
       vp=dot_product(vel,et)
       vz=dot_product(vel,normal)
       g=-dot_product(pos,saved_force(k,:))
       fz=1d0-(z/h)**2
       do j=1,nr
          d=r-cfg(12+j)
          if(abs(d)>=b)cycle
          fr=1d0-(d/b)**2
          w=fr**3*fz**3
          wr=-6d0*r*d/b**2*fr**2*fz**3
          wz=-6d0*r*z/h**2*fz**2*fr**3
          dm=rho*vol*w
          acc(:,j)=acc(:,j)+[dm,dm**2,dm*r,dm*vp,dm*vp**2,dm*r*vr,dm*g, &
               vol*p*(2d0*w+wr),vol*rho*(w+wr)*vr**2,vol*rho*wz*vr*vz, &
               dm*mesh%width(i),merge(dm,0d0,p<=0d0),1d0]
       enddo
    enddo
    end associate
#ifndef WITHOUTMPI
    if(ncpu>1)then
       call MPI_Allreduce(MPI_IN_PLACE,acc,size(acc),MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
       if(info/=MPI_SUCCESS)call fail('annulus reduction')
    endif
#endif
    if(.not.all(ieee_is_finite(acc)))call fail('nonfinite annulus integral')
    if(myid==1)then
       do j=1,nr
          write(*,'(A,3(1X,I0),16(1X,ES25.16E3))') 'RAR_ANNULUS_V1',nstep_coarse,stage,j,t,aexp,cfg(12+j),acc(:,j)
       enddo
    endif
  end subroutine rar_measure_annuli
