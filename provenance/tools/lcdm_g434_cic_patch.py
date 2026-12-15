"""Install the diagnostic in a phase-instrumented private checkout only."""
import hashlib
from pathlib import Path
import sys

SOURCE = {
    "lagRamses/init_part.f90":"cd7b0364b39dc795088644117d21896696c235b5ae6f4f933295fdc84b1df855",
    "cuRamses/move_fine.kjhan.f90":"cfc93f064ee44641ddcf9ff83951f3d2f98dac1cd908b228b5176f28f5971440",
    "cuRamses/synchro_fine.kjhan.f90":"301d74d62cfbd9f0785a9c875ea8ad6169d254d5ca43040aaf4746686f41e42c",
}


def once(text, old, new):
    if text.count(old)!=1:
        raise ValueError("Ambiguous hook "+old)
    return text.replace(old,new)


def instrument(text,stage):
    if stage:
        token = "  ! If not, rescale position at level ilevel-1"
        text = once(text,token,"  call rar_count_cic(np,ind_part,ok)\n"+token)
        token = ("end subroutine move_fine" if stage==1 else "end subroutine synchro_fine")
        return once(text,token,f"  call rar_emit_cic({stage},ilevel)\n"+token)
    inc = Path(__file__).with_name("g434_cic_trace.inc").read_text()
    text = inc+"\n"+once(text,"subroutine init_part\n  use poisson", "subroutine init_part\n  use rar_trace_store\n  use poisson")
    token = "        ! Loop over initial condition levels"
    text = once(text,token,"        call rar_begin(npartmax)\n"+token)
    token = "                       ! A one-fluid DMO GRAFIC load represents total matter,"
    text = once(text,token,"""                       if(ilevel==12)then
                          if(rar_cells(floor(xp(ipart,1)*256),floor(xp(ipart,2)*256), &
                               floor(xp(ipart,3)*256)))rar_tags(ipart)=1
                       endif
"""+token)
    token = "           if(read_ids.and.particle_outside_file)then"
    text = once(text,token,"           if(read_ids)error stop 'Trace requires RAMSES IDs'\n"+token)
    # With no external IDs the last exchange column already exists and is unused.
    for old,new in [
        ("if(read_ids)emission(icpu,1)%up(ibuf,twondim+2)=dble(idp(ind))",
         "emission(icpu,1)%up(ibuf,twondim+2)=dble(rar_tags(ind))"),
        ("if(read_ids)idp(jpart)=idp(ind)","rar_tags(jpart)=rar_tags(ind)"),
        ("if(read_ids)idp(jpart)=nint(reception(icpu,1)%up(ibuf,twondim+2),i8b)",
         "rar_tags(jpart)=nint(reception(icpu,1)%up(ibuf,twondim+2))")]:
        text = once(text,old,new)
    token = "     end if  ! GRAFIC particle initialization"
    return once(text,token,"        call rar_bind()\n"+token)


if __name__=="__main__":
    root = Path(sys.argv[1])
    if root.resolve()!=Path.cwd()/"source" or root.is_symlink():
        raise ValueError("Expected a private source checkout")
    files = {}
    for stage,(name,digest) in enumerate(SOURCE.items()):
        path = root/"patch"/name
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError("Changed "+name)
        files[path] = instrument(path.read_text(),stage)
    for path,body in files.items():
        path.write_text(body)
