"""Extend the isolated initial probe to the first descent of each coarse step."""
from pathlib import Path


def change(s,old,new):
    assert s.count(old)==1,old
    return s.replace(old,new)


path = Path('probe.inc')
s = path.read_text()
s = change(s,'  real(8) :: probe_a','''  real(8) :: probe_a
  logical :: collecting=.false.
  integer :: sequence=0''')
s = change(s,'subroutine g480_collect(n,parts,forces,full,lev)',"""subroutine g480_arm
  use amr_commons
  use g480_probe
  implicit none
  if(collecting.or..not.allocated(tag_at_id))error stop 'bad trace state'
  if(sequence>0.and.aexp<=probe_a)error stop 'non-increasing force epoch'
  probe_a=aexp
  sequence=sequence+1
  visits=0
  signal=0d0
  collecting=.true.
end subroutine g480_arm

subroutine g480_collect(n,parts,forces,full,lev)""")
s = s.replace('if(.not.allocated(tag_at_id))return','if(.not.collecting)return')
assert s.count('if(.not.collecting)return')==2
s = change(s,'     k=tag_at_id(idp(p))',"""     if(idp(p)<1.or.idp(p)>size(tag_at_id))error stop 'invalid evolving particle ID'
     k=tag_at_id(idp(p))""")
s = change(s,'  integer :: ierr,u','  integer :: ierr,u\n  character(32) :: series_file')
s = change(s,"     open(newunit=u,file='forces.bin',", """     write(series_file,'("forces_",i4.4,".bin")')sequence
     open(newunit=u,file=trim(series_file),""")
s = change(s,"'G480_INITIAL_FORCE',probe_a","'G480_SERIES_FORCE',sequence,probe_a")
s = change(s,'  deallocate(tag_at_id,visits,signal)','  collecting=.false.')
path.write_text(s)
amr = Path('source/patch/lagRamses/amr_step.jaehyun.f90')
amr.write_text(change(amr.read_text(),'        call synchro_fine(ilevel)',
                      '        if(ilevel==levelmin)call g480_arm\n        call synchro_fine(ilevel)'))
