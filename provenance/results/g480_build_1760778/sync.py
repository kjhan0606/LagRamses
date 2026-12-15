"""Isolated DMO observer. Preserve pre-kick records and add realized and predicted velocities."""
from pathlib import Path


def change(text,old,new):
    assert text.count(old)==1,old
    return text.replace(old,new)


sync = Path('source/patch/cuRamses/synchro_fine.kjhan.f90')
s = sync.read_text()
s = change(s,'  real(dp),dimension(1:nvector)::dteff',
           '  real(dp) :: g480_before(nvector,3)\n  real(dp),dimension(1:nvector)::dteff')
s = change(s,'  call g480_collect(np,ind_part,ff,ok,ilevel)',
           '''  do j=1,np
     g480_before(j,:)=vp(ind_part(j),1:3)
  end do''')
s = change(s,'  ! Update sink particle velocity using closest cloud particle',
           '''  call g480_collect(np,ind_part,ff,ok,ilevel,g480_before,dteff)
  ! Update sink particle velocity using closest cloud particle''')
assert s.index('g480_before(j,:)')<s.index('vp(ind_part(j),idim)=new_vp(j,idim)')<s.index('call g480_collect')
sync.write_text(s)

init = Path('source/patch/lagRamses/init_part.f90')
s = init.read_text()
s = change(s,'blocks=2930*64, channels=10','blocks=2930*64, channels=16')
s = change(s,'subroutine g480_collect(n,parts,forces,full,lev)',
           'subroutine g480_collect(n,parts,forces,full,lev,before,steps)')
s = change(s,'  real(dp) :: forces(nvector,3)','  real(dp) :: forces(nvector,3),before(nvector,3),steps(nvector)')
s = change(s,'     signal(8:10,b)=signal(8:10,b)+vp(p,1:3)',
           '''     signal(8:10,b)=signal(8:10,b)+before(j,:)
     signal(11:13,b)=signal(11:13,b)+vp(p,1:3)
     signal(14:16,b)=signal(14:16,b)+0.5d0*steps(j)*forces(j,:)''')
s = change(s,'     write(u)probe_a,signal\n     close(u)',
           '''     write(u)probe_a,signal(1:10,:)
     close(u)
     write(series_file,'("kicks_",i4.4,".bin")')sequence
     open(newunit=u,file=trim(series_file),status='new',access='stream',form='unformatted')
     write(u)probe_a,signal(11:16,:)
     close(u)
     write(*,*)'G480_SYNC_KICK',sequence,probe_a''')
init.write_text(s)
