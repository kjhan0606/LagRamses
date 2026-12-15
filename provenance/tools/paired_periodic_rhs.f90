program paired_periodic_rhs
  use iso_fortran_env, only: dp=>real64
  implicit none
  integer,parameter :: n=4544
  integer :: ids(n),levels(n),i,phase,cell,level,ii(1)
  real(dp) :: density(n,2),volume(n),xyz(3),width,rho_in,rho_out,p
  logical :: seen(n)
  open(10,file='composite_epoch_00000_leaf.tsv',status='old')
  do i=1,3
     read(10,*)
  enddo
  do i=1,n
     read(10,*)ids(i),levels(i),xyz,width,density(i,1)
     if(width/=0.5d0**levels(i))error stop 'width mismatch'
     volume(i)=width**3
  enddo
  close(10)
  if(sum(volume)/=1d0)error stop 'volume mismatch'
  open(11,file='gravity_kicks_00000.tsv',status='old')
  read(11,*)
  seen=.false.
  do i=1,n
     read(11,*)phase,cell,level,rho_in,rho_out
     ii=findloc(ids,cell)
     if(phase/=0.or.ii(1)==0)error stop 'wrong cell'
     if(seen(ii(1)).or.level/=levels(ii(1)).or.rho_in/=density(ii(1),1))error stop 'bad join'
     seen(ii(1))=.true.
     density(ii(1),2)=rho_out
  enddo
  close(11)
  if(.not.all(seen))error stop 'incomplete receiver list'
  do i=1,2
     p=1.5d0*real(real(0.0493017d0),dp)*merge(1.9999999552965164d-2,2.0012598145358974d-2,i==1)
     call check(i,density(:,i),p)
  enddo
contains
  subroutine check(epoch,rho,coeff)
    integer,intent(in)::epoch
    real(dp),intent(in)::rho(:),coeff
    real(dp)::total,b(n),center(n),norm,offset,old,corrected,shift
    real(16)::ref(n),v(n)
    total=sum(volume)
    b=coeff*(rho-sum(rho*volume)/total)
    norm=sqrt(sum(volume*b*b))
    offset=sum(b*volume)/total
    old=abs(offset)*sqrt(total)/norm
    center=b-offset
    corrected=abs(sum(center*volume))/sqrt(total*sum(center*center*volume))
    v=real(volume,16)
    ref=real(coeff,16)*(real(rho,16)-sum(real(rho,16)*v)/sum(v))
    shift=maxval(abs(center-real(ref,dp)))/norm
    write(*,'(I2,6(1X,ES24.15E3))')epoch,norm,offset,old,corrected,shift,maxval(abs(center-b))
    if(corrected>1.d-12.or.shift>1.d-12)error stop 'residual projection mismatch'
  end subroutine
end program
