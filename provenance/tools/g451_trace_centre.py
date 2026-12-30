"""Build a private G451 LCDM diagnostic by recompiling only the sink object."""
from pathlib import Path
import shlex
import subprocess
import sys

# The cloud is gathered at level 1 before deletion. No change to particle
# state or decision thresholds. Levelp is also reported independently of the
# grid lists to distinguish detached particles from physical deletion.
trace = """
subroutine rar_trace_central(label)
  use amr_commons
  use pm_commons
  implicit none
  character(*),intent(in)::label
  integer::i,j,grid,cpu,g,nactive,nhit,slot,nlist,nhitlist
  real(dp)::dmin,d
  if(nsink/=1.or.nstep_coarse/=2)return
  nactive=0;nhit=0;slot=0;dmin=huge(1d0)
  do i=1,npartmax
     if(levelp(i)<=0)cycle
     if(ptypep(i)/=PTYPE_SINK.or.idp(i)/=-1)cycle
     nactive=nactive+1
     d=maxval(abs(xp(i,1:3)-xsink(1,1:3)))
     if(d==0d0)nhit=nhit+1
     if(d<dmin)then
        dmin=d
        slot=i
     endif
  enddo
  nlist=0;nhitlist=0
  if(label/='entry'.and.label/='descended')then
     do cpu=1,ncpu
        grid=headl(cpu,1)
        do g=1,numbl(cpu,1)
           if(grid<1.or.grid>size(numbp))error stop 40
           i=headp(grid)
           do j=1,numbp(grid)
              if(i<1.or.i>npartmax)error stop 41
              if(ptypep(i)==PTYPE_SINK.and.idp(i)==-1)then
                 nlist=nlist+1
                 if(all(xp(i,1:3)==xsink(1,1:3)))nhitlist=nhitlist+1
              endif
              i=nextp(i)
           enddo
           grid=next(grid)
        enddo
     enddo
  endif
  write(*,'(a,1x,a,7(1x,i0),4(1x,es26.17e3))')'RAR_CENTRE_V1',label,myid,nactive,nhit, &
       nlist,nhitlist,slot,numbp_free,dmin,xsink(1,1:3)
  flush(6)
end subroutine
"""


def build(directory):
    binary = directory/'source/bin'
    patch = directory/'source/patch/lagRamses'
    src = 'sink_particle.kjhan.f90'
    obj = 'sink_particle.kjhan.o'
    raw = Path(src).read_text()
    assert raw == (patch/src).read_text()
    for line, stage in [
            ("  if(verbose)write(*,*)' Entering create_sink'", 'entry'),
            ("  call diag_check_nan('sink_post_killtree')", 'descended'),
            ("  call diag_check_nan('sink_post_makesink')", 'gathered'),
            ("  call kjhan_kill_cloud(1)", 'removed'),
            ("  if(.not.qh_sink_sources)call kjhan_update_sink_position_velocity", 'moved'),
            ("  call merge_sink(1)", 'merged'),
            ("  call kjhan_sync_sink_particle_coordinates", 'rebuilt')]:
        assert raw.count(line+'\n') == 1, line
        raw = raw.replace(line+'\n', line+"\n  call rar_trace_central('"+stage+"')\n")
    Path('trace.f90').write_text(raw + '\n' + trace)

    def command(target):
        line, = [s for s in (directory/'make.log').read_text().splitlines()
                 if s.startswith('mpiifx ') and (' -o '+target+' ') in s+' ']
        return shlex.split(line)

    def run(cmd):
        print(shlex.join(cmd), flush=True)
        subprocess.run(cmd, check=True)

    args = command(obj)
    assert '-DRAR_POPIII_L_MPI' in args and '../patch/lagRamses/'+src in args
    args[args.index('../patch/lagRamses/'+src)] = 'trace.f90'
    args[args.index('-I../patch/lagRamses')] = '-I'+str(patch)
    run(args+['-I'+str(binary)])
    args = command('ramses_final3d')
    assert args.count(obj) == 1
    args[args.index('ramses_final3d')] = 'trace3d'
    run([str(binary/t) if t.endswith('.o') and t != obj else t for t in args])


if __name__ == '__main__':
    build(Path(sys.argv[1]))
