"""Isolated single-rank GRAFIC sampling and leaf diagnostics for a small wave."""
from pathlib import Path
import shlex
import subprocess
import sys
import numpy as np

def build(donor, fixed_source=None, include_parents=False):
    # The original reader provides the gas, particle mass and velocity units.
    # Change only the sampling of the same periodic displacement and velocity.
    changes = {'init_part': ('        ! Initial particle number', """
        block
          integer :: unit,side,axis
          real(dp) :: total
          if(ncpu/=1.or.ipart/=512.or.read_ids.or.levelmin/=3.or..not.read_pos)error stop 81
          total=sum(mp(1:ipart))
          open(newunit=unit,file='load.bin',status='old',access='stream',form='unformatted')
          read(unit)side
          if(side<8.or.side>128.or.side**3>npartmax)error stop 82
          if(side>8)then
             ipart=side**3
             do axis=1,3
                read(unit)xp(1:ipart,axis),vp(1:ipart,axis)
             enddo
             vp(1:ipart,:)=vp(1:ipart,:)*dfact(3)*0.125_dp/dxini(3)/vfact(3)
             mp(1:ipart)=total/ipart
          endif
          close(unit)
          write(*,*)'DISC_LOAD',ipart,sum(mp(1:ipart))
        end block
"""), 'force_fine.kjhan': ('  rho_loc =0.0; rho_all =0.0', """
  block
    integer :: u,g,c,ii,jj
    open(newunit=u,file='leaf.txt',position='append',status='unknown')
    do ii=1,active(ilevel)%ngrid
       g=active(ilevel)%igrid(ii)
       do jj=1,twotondim
          c=ICELL_OF(g,jj)
          if(son(c)/=0)cycle
          write(u,'(2I5,8ES25.16)')nstep_coarse,ilevel,aexp, &
               (xg(g,1:3)+xc(jj,:)-skip_loc)*scale,rho(c),f(c,1:3)
       enddo
    enddo
    close(u)
  end block
""")}
    if include_parents:
        anchor,part=changes['force_fine.kjhan']
        assert part.count('if(son(c)/=0)cycle')==1
        changes['force_fine.kjhan']=(anchor,part.replace('if(son(c)/=0)cycle',''))
    if fixed_source is not None:
        del changes['init_part']
        changes['amr_step.jaehyun']=fixed_source
    targets=tuple(' -o '+name+'.o' for name in changes)
    lines=[shlex.split(s) for s in (donor/'make.log').read_text().splitlines()
           if s.startswith('mpiifx ') and (s.endswith(targets) or ' -o ramses_final3d ' in s)]
    src=donor/'source/bin'
    for module,(anchor,part) in changes.items():
        cmd,=[c for c in lines if c[-2:]==['-o',module+'.o']]
        f=Path(module+'.f90')
        code=(src/cmd[cmd.index('-c')+1]).read_text()
        assert code.count(anchor)==1
        f.write_text(code.replace(anchor,part+anchor))
        flags=[arg.replace('-I../patch/',f'-I{src}/../patch/') for arg in cmd[:cmd.index('-c')]]
        subprocess.run(flags+['-I'+str(src),'-c',str(f),'-o',module+'.o'],check=True)
    cmd,=[c for c in lines if 'ramses_final3d' in c]
    subprocess.run([str(src/a) if a.endswith('.o') and a[:-2] not in changes else a for a in cmd],check=True)

def generate(n):
    # Real periodic cardinal interpolant. The even-grid Nyquist term has half weight.
    q=(np.arange(n)+.5)/n
    d=q[:,None]-(np.arange(8)+.5)/8
    W=(1+2*sum(np.cos(2*np.pi*j*d) for j in range(1,4))+np.cos(8*np.pi*d))/8
    if n==8: np.testing.assert_allclose(W,np.eye(8),atol=2.e-15)
    with (Path(str(n))/'load.bin').open('xb') as stream:
        np.array([n],dtype='<i4').tofile(stream)
        for dim,axis in enumerate('xyz'):
            for field in ('posc','velc'):
                y=np.fromfile('ic3/ic_'+field+axis,dtype='<f4',offset=56).reshape(8,66)[:,1:-1].reshape(8,8,8)
                values=np.einsum('ia,jb,kc,abc->ijk',W,W,W,y,optimize=True)
                if field=='posc':
                    values=values/(16*.6736)+q.reshape([n if i==2-dim else 1 for i in range(3)])
                assert np.isfinite(values).all()
                values.astype('<f8').tofile(stream)

if __name__=='__main__':
    build(Path(sys.argv[1]))
    for n in (8,16,32,64,128):generate(n)
