"""Add read-only DMO coverage and mass counts to an isolated reader build."""
from pathlib import Path

source = Path('source/patch/lagRamses/init_part.f90')
text = source.read_text()


def insert(marker, extra):
    global text
    assert text.count(marker)==1, marker
    text = text.replace(marker,marker+'\n'+extra)


insert('  integer::npart2,ndim2,ncpu2,ptype_layout_status', '''  integer,allocatable::trace_map(:,:,:),trace_hits(:,:),trace_sum(:,:)
  integer::trace_i,trace_unit,trace_base(3),trace_index,trace_xyz(3),trace_w,trace_k''')
insert('        ! Reading initial conditions GRAFIC2 multigrid arrays', '''        if(hydro.or.levelmin/=8.or.(nlevelmax/=11.and.nlevelmax/=12))error stop 'G480 reader only'
        trace_w=2**(nlevelmax-levelmin)
        allocate(trace_map(0:255,0:255,0:255),trace_hits(trace_w**3,2930),trace_sum(trace_w**3,2930))
        trace_map=0
        trace_hits=0
        open(newunit=trace_unit,file='target.xyz',action='read',status='old')
        do trace_i=1,2930
           read(trace_unit,*)trace_base
           if(any(trace_base<0).or.any(trace_base>=256))error stop 'invalid trace cell'
           trace_map(trace_base(1),trace_base(2),trace_base(3))=trace_i
        enddo
        close(trace_unit)''')
insert('                       else\n                          mp(ipart)=0.5d0**(3*ilevel)', '''                          if(ilevel==nlevelmax)then
                             trace_xyz=floor(xp(ipart,1:3)*2**ilevel)
                             if(any(trace_xyz<0).or.any(trace_xyz>=2**ilevel))error stop 'invalid undisplaced site'
                             trace_base=trace_xyz/trace_w
                             trace_index=trace_map(trace_base(1),trace_base(2),trace_base(3))
                             if(trace_index>0)then
                                trace_xyz=mod(trace_xyz,trace_w)
                                trace_k=1+trace_xyz(1)+trace_w*(trace_xyz(2)+trace_w*trace_xyz(3))
                                trace_hits(trace_k,trace_index)=trace_hits(trace_k,trace_index)+1
                             endif
                          endif''')
insert("        call rar_g434_phase('loaded')",'''        call MPI_REDUCE(trace_hits,trace_sum,size(trace_hits),MPI_INTEGER,MPI_SUM,0,MPI_COMM_WORLD,info)
        if(myid==1)write(*,'(A,3(1X,I0))') 'G480_SITES',size(trace_hits),count(trace_sum==0),count(trace_sum>1)
        deallocate(trace_map,trace_hits,trace_sum)''')
insert('  use pm_commons, only: xp,vp,mp,npart','  use amr_parameters, only: levelmin,nlevelmax')
insert('  integer :: p,i,k,bad','  integer(kind=8) :: bins(8:12)\n  integer :: lev')
insert('  total=0_8','  bins=0_8')
insert('     h=[17_8,31_8]', '''     do lev=levelmin,nlevelmax
        if(row(7)==0.5d0**(3*lev))then
           bins(lev)=bins(lev)+1_8
           exit
        endif
     enddo
     if(lev>nlevelmax)bad=bad+1''')
insert("  write(*,'(A,1X,A,5(1X,I0))') 'RAR_G434_PHASE_V1',stage,myid,npart,bad,total",
       "  write(*,'(A,1X,A,6(1X,I0))') 'G480_BINS',stage,myid,bins")
source.write_text(text)
