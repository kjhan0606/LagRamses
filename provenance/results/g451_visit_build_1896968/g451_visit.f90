! Observational hook for a private G451 replay. The simulation arrays are read only.
! ID, the levels that visited its slot, and levelp occupy the first eight bytes.
subroutine g451_visit_log(label)
  use pm_commons
  use amr_commons
  implicit none
  character(len=*), intent(in) :: label
  integer, parameter :: chunk=32768
  integer :: level, index_grid, grid, domain, k, part, fd, fill, idx
  integer, allocatable :: visited(:)
  integer(i8b), allocatable :: block_data(:,:)
  integer(i8b) :: stats(4,8:12)
  character(96) :: path
  logical :: merged
  if (nstep_coarse/=572) return
  merged=label=='before_agn'
  if (.not.merged.and.label/='after_cooling') return
  if (levelmin/=8.or.ndim/=3.or.nlevelmax/=20.or.storage_size(0.0_dp)/=64) error stop 'unexpected G451 layout'
  if (any(numbtot(1,13:nlevelmax)>0)) error stop 'unexpected refinement'
  allocate(visited(size(idp)),block_data(8,chunk))
  visited=0
  stats=0
  if (merged) then
     level=levelmin
     do domain=1,ncpu
        grid=headl(domain,level)
        do index_grid=1,numbl(domain,level)
           call inspect(grid)
           grid=next(grid)
        end do
     end do
  else
     do level=levelmin,12
        do index_grid=1,active(level)%ngrid
           call inspect(active(level)%igrid(index_grid))
        end do
        do domain=1,ncpu
           if (domain==myid) cycle
           do index_grid=1,reception(domain,level)%ngrid
              grid=reception(domain,level)%igrid(index_grid)
              stats(4,level)=stats(4,level)+numbp(grid)
           end do
        end do
     end do
  end if
  write(path,'("visits_",A,"_",I5.5,".bin")') trim(label),myid
  open(newunit=fd,file=trim(path),access='stream',form='unformatted',status='new',action='write')
  fill=0
  do idx=1,size(visited)
     if (visited(idx)==0) cycle
     if (idp(idx)<1.or.idp(idx)>51043042.or.ptypep(idx)/=PTYPE_DM) error stop 'unexpected G451 particle'
     if (levelp(idx)<0.or.levelp(idx)>20) error stop 'bad particle level'
     fill=fill+1
     block_data(1,fill)=ior(int(idp(idx),i8b),ior(shiftl(int(visited(idx),i8b),32),shiftl(int(levelp(idx),i8b),48)))
     block_data(2:4,fill)=transfer(xp(idx,1:3),[0_i8b],3)
     block_data(5:7,fill)=transfer(vp(idx,1:3),[0_i8b],3)
     block_data(8,fill)=transfer(mp(idx),0_i8b)
     if (fill==chunk) then
        write(fd) block_data
        fill=0
     end if
  end do
  if (fill>0) write(fd) block_data(:,1:fill)
  close(fd)
  do level=levelmin,12
     write(*,'(A,1X,A,1X,7(I0,1X))') 'G451_VISIT_V1',trim(label),myid,level,stats(:,level),numbp_free
  end do
  deallocate(visited,block_data)
contains
  subroutine inspect(igrid)
    integer, intent(in) :: igrid
    if (igrid<1.or.igrid>size(numbp)) error stop 'bad grid'
    part=headp(igrid)
    do k=1,numbp(igrid)
       if (part<1.or.part>size(visited)) error stop 'bad particle slot'
       stats(1,level)=stats(1,level)+1
       if (visited(part)/=0) stats(2,level)=stats(2,level)+1
       if (btest(visited(part),level-levelmin)) stats(3,level)=stats(3,level)+1
       visited(part)=ibset(visited(part),level-levelmin)
       part=nextp(part)
    end do
  end subroutine inspect
end subroutine g451_visit_log
