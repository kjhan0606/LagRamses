"""Apply read-only serial L8 diagnostics to an isolated 56bc54a checkout."""
from pathlib import Path

hydro=Path('source/patch/cuRamses/godunov_fine.kjhan.f90')
step=Path('source/patch/lagRamses/amr_step.jaehyun.f90')


def insert(path,anchor,phase,after=False):
    text=path.read_text()
    if text.count(anchor)!=1:
        raise ValueError(anchor)
    call=f"  if(ilevel==8.and.nstep_coarse==11)call rar_eint_trace12({phase},ilevel)"
    lines=[anchor,call] if after else [call,anchor]
    path.write_text(text.replace(anchor,'\n'.join(lines)))


insert(hydro,'  ! Add gravity source terms to unew',1)
insert(hydro,'     call add_pdv_source_terms(ilevel)',2)
insert(hydro,'  ! Set uold to unew for myid cells',3)
insert(step,'     call set_uold(ilevel)',4,True)
insert(step,"     call diag_check_eint('godunov+sync',ilevel)",5,True)
insert(step,"  call diag_check_eint('cooling',ilevel)",6,True)
with hydro.open('a') as stream:
    stream.write(Path('g434_trace12.inc').read_text())
