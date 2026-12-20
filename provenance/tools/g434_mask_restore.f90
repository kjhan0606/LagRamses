! Group 434 diagnostic only. Read a manifest-verified, pre-transport centre
! list into a fresh process. Do not advance the epoch of the next sample.
subroutine restore_expansion(path,epoch)
  use expansion_mask,only:centers,ncenter,capacity,sample_step,nstep_coarse
  use iso_fortran_env,only:iostat_end
  implicit none
  character(*),intent(in)::path
  integer,intent(in)::epoch
  integer::unit,status,saved,n,i,xyz(3),tmp(3,capacity)
  character(128)::line
  if(ncenter/=0.or.sample_step/=-1.or.epoch/=nstep_coarse)error stop 171
  open(newunit=unit,file=path,status='old',action='read',iostat=status)
  if(status/=0)error stop 172
  line=''
  read(unit,'(A)',iostat=status)line
  if(status/=0.or.trim(line)/='G434_CENTRES_V1')error stop 173
  saved=-1;n=-1
  read(unit,*,iostat=status)saved,n
  if(status/=0)error stop 174
  if(saved/=epoch.or.n<1.or.n>capacity)error stop 175
  do i=1,n
     xyz=-1
     read(unit,*,iostat=status)xyz
     if(status/=0)error stop 176
     if(any(xyz<0).or.any(xyz>=4096))error stop 177
     if(any(all(tmp(:,:i-1)==spread(xyz,2,i-1),dim=1)))error stop 178
     tmp(:,i)=xyz
  enddo
  read(unit,'(A)',iostat=status)line
  if(status/=iostat_end)error stop 179
  close(unit)
  centers(:,:n)=tmp(:,:n)
  ncenter=n
end subroutine
