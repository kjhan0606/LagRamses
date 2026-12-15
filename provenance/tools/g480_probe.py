"""Isolated DMO diagnostic. Carry site labels in the unused no-ID GRAFIC slot."""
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
init.write_text(s+'\n'+Path('probe.inc').read_text())
sync = src/'cuRamses/synchro_fine.kjhan.f90'
sync.write_text(change(sync.read_text(),'  ! Compute individual time steps',
                       '  call g480_collect(np,ind_part,ff,ok,ilevel)\n  ! Compute individual time steps'))
time = src/'cuRamses/update_time.f90'
# The coarse counter is still zero at the first fine time update.
marker = '  if(nstep_coarse .ne. nstep_coarse_old)then'
time.write_text(change(time.read_text(),marker,'  call g480_flush\n'+marker))
