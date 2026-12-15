"""Add read-only L8 pre-flux, stencil and face logging for the six replay sites."""
import csv
from pathlib import Path
from hashlib import sha256

target = Path("cells.csv")
if sha256(target.read_bytes()).hexdigest() != "a42ed553b18ee0c5dd0151bb860943670b092bb4320748477d178838ad4fcbd0":
    raise ValueError("Unexpected Group 434 targets")
with target.open() as f:
    sites = [tuple(float(row[k])*512 for k in "xyz") for row in csv.DictReader(f)]
if len(set(sites)) != 6 or len(sites) != 6 or not all(a.is_integer() and a%2 for site in sites for a in site):
    raise ValueError("Require six distinct L8 centres in half-cell units")
coords = ", &\n       ".join(",".join(str(int(a)) for a in t) for t in sites)
path = Path("source/patch/cuRamses/godunov_fine.kjhan.f90")
text = path.read_text()


def capture(phase, grid, count, payload):
    # Target by lattice position, never by transient MPI rank or grid index.
    return f"""  if(ilevel==8.and.nstep_coarse==11)then
    block
      integer,parameter :: site(3,6)=reshape((/ &
       {coords}/),(/3,6/))
      integer :: lane,oct,ig0,ic0,locus(3),coarse(3),s0,unit0,ix0,iy0,iz0,axis,side,face(3)
      character(len=64) :: record
      coarse=(/icoarse_min,jcoarse_min,kcoarse_min/)
      do lane=1,{count}
        ig0={grid}
        do oct=1,8
          locus=nint((xg(ig0,1:3)-real(coarse,dp))*512.d0)+ &
               2*(/ibits(oct-1,0,1),ibits(oct-1,1,1),ibits(oct-1,2,1)/)-1
          do s0=1,6
            if(any(locus/=site(:,s0)))cycle
            ic0=ICELL_OF(ig0,oct)
            write(record,'("site_",i1,"_{phase}.txt")')s0
            open(newunit=unit0,file=record,status='new',action='write')
            write(unit0,'(a,1x,9(i0,1x))')'RAR_SITE12_{phase}',s0,myid,ic0,ig0,oct,locus,son(ic0)
            write(unit0,'(22(es26.17e3,1x))')dtnew(ilevel),enew(ic0),divu(ic0),unew(ic0,1:18)
{payload}
            close(unit0)
          enddo
        enddo
      enddo
    end block
  endif
"""


def add(source, marker, block):
    if source.count(marker) != 1 or max(map(len,block.splitlines())) > 120:
        raise ValueError(marker)
    return source.replace(marker, block+marker)


text = add(text, "  ! Set unew to 0 for virtual boundary cells",
           capture("entry", "active(ilevel)%igrid(lane)", "active(ilevel)%ngrid",
                   "            write(unit0,'(18(es26.17e3,1x))')uold(ic0,1:18)"))
a = text.index("\nsubroutine godfine1(")
b = text.index("\nend subroutine godfine1", a)
chunk = text[a:b]
chunk = add(chunk, "  ! Compute flux using second-order Godunov method",
            capture("stencil","ind_grid(lane)","ngrid","""            write(unit0,'(4(es26.17e3,1x))')dx,gamma,smallr,smallc
            do iz0=ku1,ku2
              do iy0=ju1,ju2
                do ix0=iu1,iu2
                  write(unit0,'(4(i0,1x),21(es26.17e3,1x))')ix0,iy0,iz0, &
                    merge(1,0,ok(lane,ix0,iy0,iz0)),uloc(lane,ix0,iy0,iz0,:),gloc(lane,ix0,iy0,iz0,:)
                enddo
              enddo
            enddo"""))
chunk = add(chunk, "  ! Conservative update at level ilevel\n",
            capture("faces","ind_grid(lane)","ngrid","""            do axis=1,3
              do side=0,1
                face=1+(/ibits(oct-1,0,1),ibits(oct-1,1,1),ibits(oct-1,2,1)/)
                face(axis)=face(axis)+side
                ix0=face(1)
                iy0=face(2)
                iz0=face(3)
                write(unit0,'(2(i0,1x),20(es26.17e3,1x))')axis,side, &
                   flux(lane,ix0,iy0,iz0,:,axis),tmp(lane,ix0,iy0,iz0,:,axis)
              enddo
            enddo"""))
path.write_text(text[:a]+chunk+text[b:])
