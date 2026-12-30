  subroutine g451_qfield(mesh,gas,potential,gradient,acc0,ext,res,bal)
    ! The two Poisson solves have finished. Read the first field with
    ! the same distributed gradient operator as the second.
    type(composite_mesh_t),intent(in) :: mesh
    real(dp),intent(in) :: gas(:),potential(:),gradient(:,:),acc0,ext(3),res(2),bal
    real(dp),allocatable :: slopes(:,:)
    logical,allocatable :: boundary(:)
    integer(i8b),allocatable :: keys(:)
    integer(i8b) :: xyz(3),oct(3),side,addr
    integer :: lev,i,j,lo,hi,mid,n,epoch,fd,stat,face,a,b,child,edge
    integer :: first(20),last(20),counts(0:1,20)
    real(dp) :: sums(27,0:1,20,2),row(27),gn(3),gq(3),alg(3),mag,perp2,x(3),proj(3),w(2)
    character(len=64) :: filename
    if(.not.qh_checkpoint_restored.or..not.use_mond.or..not.qh_mpi.or.any(ext/=0d0)) &
         call fail('expected a periodic QUMOND restart without an imposed field')
    if(npart/=0.or.nsink/=0.or.nvar/=19.or.acc0<=0d0.or.boxlen/=1d0)call fail('qfield gas layout')
    open(newunit=fd,file='clock_cells.txt',status='old',action='read')
    read(fd,*) epoch,n
    if(epoch/=nstep_coarse.or.epoch/=source_generation.or.n<1.or.n>100000)call fail('qfield epoch')
    allocate(keys(n))
    first=n+1;last=0
    do i=1,n
       read(fd,*)lev,keys(i)
       if(lev<8.or.lev>20)call fail('qfield level')
       if(last(lev)>0)then
          if(last(lev)/=i-1.or.keys(last(lev))>=keys(i))call fail('qfield key order')
       endif
       first(lev)=min(first(lev),i);last(lev)=i
    enddo
    close(fd)
    allocate(slopes(3,mesh%n),boundary(mesh%n))
    call composite_slopes(mesh,potential,slopes,stat,partition)
    if(stat/=0)call fail('qfield slope')
    boundary=.false.
    do face=1,mesh%nface
       a=mesh%left(face);b=mesh%right(face)
       if(mesh%level(a)==mesh%level(b))cycle
       if(a<=mesh%n)boundary(a)=.true.
       if(b<=mesh%n)boundary(b)=.true.
    enddo
    write(filename,'("qfield_cells_",I5.5,".txt")')myid
    open(newunit=fd,file=filename,status='new',action='write')
    counts=0;sums=0d0
    do i=1,mesh%n
       lev=mesh%level(i)
       if(lev<8.or.lev>20.or.last(lev)==0)call fail('qfield missing samples on occupied level')
       edge=merge(1,0,boundary(i))
       x=mesh%center(:,i)-0.5d0
       gn=-slopes(:,i);gq=-gradient(:,i)
       mag=sqrt(sum(gn**2))
       alg=0d0;proj=0d0
       if(mag>0d0)then
          alg=(0.5d0+sqrt(0.25d0+acc0/mag))*gn
          proj=gn*(sum(gn*gq)/mag**2)
       endif
       perp2=sum((gq-proj)**2)
       row=[1d0,gn,gq,alg,sum(gn**2),sum(gq**2),sum(alg**2),sum(gq*alg),sum(gq*gn), &
            sum((gq-alg)**2),perp2,merge(1d0,0d0,sum(gq*gn)<0d0),mag,sqrt(sum(gq**2)), &
            sqrt(sum(alg**2)),x,sum(x*gn),sum(x*gq),sum(x*alg)]
       w=mesh%volume(i)*[gas(i),uold(mesh%cell(i),19)]
       counts(edge,lev)=counts(edge,lev)+1
       do j=1,2
          sums(:,edge,lev,j)=sums(:,edge,lev,j)+w(j)*row
       enddo
       side=2_i8b**(lev-1)
       xyz=floor(mesh%center(:,i)/mesh%width(i),kind=i8b)
       oct=xyz/2_i8b
       child=int(mod(xyz(1),2_i8b)+2*mod(xyz(2),2_i8b)+4*mod(xyz(3),2_i8b))
       addr=8_i8b*((oct(1)*side+oct(2))*side+oct(3))+child
       lo=first(lev);hi=last(lev)
       do while(lo<=hi)
          mid=(lo+hi)/2
          if(keys(mid)<addr)then
             lo=mid+1
          else if(keys(mid)>addr)then
             hi=mid-1
          else
             write(fd,'(3(I0,1X),11(ES26.17E3,1X))')lev,addr,edge,mesh%center(:,i),gas(i),w(2)/mesh%volume(i),gn,gq
             exit
          endif
       enddo
    enddo
    close(fd)
    if(sum(counts)/=mesh%n.or..not.all(ieee_is_finite(sums)))call fail('qfield sums')
    write(filename,'("qfield_moments_",I5.5,".txt")')myid
    open(newunit=fd,file=filename,status='new',action='write')
    write(fd,'(3(I0,1X),6(ES26.17E3,1X))')myid,epoch,mesh%n,aexp,t,acc0,res,bal
    do lev=8,20
       do edge=0,1
          if(counts(edge,lev)==0)cycle
          write(fd,'(3(I0,1X),54(ES26.17E3,1X))')lev,edge,counts(edge,lev),sums(:,edge,lev,:)
       enddo
    enddo
    close(fd)
  end subroutine g451_qfield
