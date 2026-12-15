"""Write one buffered particle catalogue per rank only at the final requested coarse step."""
from pathlib import Path
path = Path('source/patch/cuRamses/update_time.f90')
text = path.read_text()
for marker,addition in [
    ('  logical,allocatable :: visited(:)',"""
  integer :: trace_unit,trace_count
  character(len=40) :: trace_file
  real(kind=8),allocatable :: trace_row(:,:)"""),
    ('  allocate(visited(size(idp)))',"""
  if(nstep_coarse==nstepmax)then
     write(trace_file,'(A,I3.3,A)')'G480_POSITION_',myid,'.bin'
     open(newunit=trace_unit,file=trace_file,access='stream',form='unformatted',status='new',action='write')
     allocate(trace_row(5,8192))
     trace_count=0
  endif"""),
    ('                 bins(b,l)=bins(b,l)+1',"""
                 if(nstep_coarse==nstepmax)then
                    trace_count=trace_count+1
                    trace_row(:,trace_count)=[dble(idp(p)),dble(100*b+l),xp(p,1:3)]
                    if(trace_count==8192)then
                       write(trace_unit)trace_row
                       trace_count=0
                    endif
                 endif"""),
    ('  deallocate(visited)',"""
  if(nstep_coarse==nstepmax)then
     if(trace_count>0)write(trace_unit)trace_row(:,1:trace_count)
     close(trace_unit)
     deallocate(trace_row)
  endif""")]:
    assert text.count(marker)==1,marker
    text = text.replace(marker,marker+addition)
path.write_text(text)
