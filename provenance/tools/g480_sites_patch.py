"""Use existing GRAFIC tag propagation and export only the 2930 parent cells."""
from pathlib import Path

def change(s, old, new):
    assert s.count(old)==1, old
    return s.replace(old,new)


src = Path('source/patch')
init = src/'lagRamses/init_part.f90'
s = init.read_text()
s = change(s,'  integer::trace_i,','  integer,allocatable::tags480(:)\n  integer::trace_i,')
s = change(s,'        trace_hits=0','''        trace_hits=0
        allocate(tags480(npartmax))
        tags480=0''')
s = change(s,'                       if(ndim>0)xp(ipart,1)=xg(ind_grid(i),1)+xc(ind,1)',
           '''                       if(ipart>size(tags480))error stop 'increase initial particle capacity'
                       if(ndim>0)xp(ipart,1)=xg(ind_grid(i),1)+xc(ind,1)''')
s = change(s,'                                trace_hits(trace_k,trace_index)=trace_hits(trace_k,trace_index)+1',
           '''                                trace_hits(trace_k,trace_index)=trace_hits(trace_k,trace_index)+1
                                tags480(ipart)=trace_k+(trace_index-1)*trace_w**3''')
s = change(s,'           if(read_ids.and.particle_outside_file)then',
           "           if(read_ids)error stop 'probe requires unused ID slot'\n           if(read_ids.and.particle_outside_file)then")
for old,new in [
    ('if(read_ids)emission(icpu,1)%up(ibuf,twondim+2)=dble(idp(ind))',
     'emission(icpu,1)%up(ibuf,twondim+2)=dble(tags480(ind))'),
    ('if(read_ids)idp(jpart)=idp(ind)','tags480(jpart)=tags480(ind)'),
    ('if(read_ids)idp(jpart)=nint(reception(icpu,1)%up(ibuf,twondim+2),i8b)',
     "if(jpart>size(tags480))error stop 'probe receive overflow'\n              tags480(jpart)=nint(reception(icpu,1)%up(ibuf,twondim+2))")]:
    s = change(s,old,new)
s = change(s,'     end if  ! GRAFIC particle initialization',
           '''        call g480_probe_init(tags480,npart_cpu(ncpu))
        deallocate(tags480)
     end if  ! GRAFIC particle initialization''')
init.write_text(s+"""
subroutine g480_probe_init(tags,total)
  use amr_commons
  use pm_commons
  implicit none
  include 'mpif.h'
  integer :: tags(*),p,ierr,unit480
  integer(i8b) :: total
  integer,allocatable :: keys(:)
  if(total/=30465513)error stop 'unexpected Group 480 size'
  allocate(keys(total))
  keys=0
  do p=1,npart
     if(idp(p)<1.or.idp(p)>total)error stop 'bad trace identity'
     keys(idp(p))=tags(p)
  enddo
  call MPI_ALLREDUCE(MPI_IN_PLACE,keys,size(keys),MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
  if(count(keys>0)/=2930*512)error stop 'incomplete labels'
  if(myid==1)then
     open(newunit=unit480,file='G480_SITE_KEYS.bin',access='stream',form='unformatted',status='new')
     write(unit480)keys
     close(unit480)
  endif
  deallocate(keys)
end subroutine g480_probe_init
""")

# Keep just the target rows on this extra pass.
path = Path('source/patch/cuRamses/update_time.f90')
s = path.read_text()
s = change(s,'  integer :: trace_unit,trace_count',"""  integer :: trace_unit,trace_count
  integer,allocatable :: site480(:)""")
s = change(s,'     allocate(trace_row(9,8192))',"""     allocate(trace_row(9,8192),site480(30465513))
     open(newunit=trace_count,file='G480_SITE_KEYS.bin',access='stream',form='unformatted',status='old',action='read')
     read(trace_count)site480
     close(trace_count)""")
s = change(s,'                    trace_count=trace_count+1',"""                    if(site480(idp(p))>0)then
                    trace_count=trace_count+1""")
s = change(s,'                       trace_count=0','                       trace_count=0\n                    endif')
path.write_text(s)
