"""Fixed periodic contrast in an isolated diagnostic executable."""
from pathlib import Path
import sys
import numpy as np
from peak_disc_load import build

# Stage exact cell means and centre accelerations from the band-limited IC.
# GRAFIC stores x fastest. The k=0 and ambiguous Nyquist planes are excluded.
def generate():
    d=np.fromfile('ic3/ic_deltab',offset=56,dtype='<f4').reshape(8,66)[:,1:-1]
    d=d.reshape(8,8,8).transpose(2,1,0).astype(float)
    k=np.stack(np.meshgrid(*([np.fft.fftfreq(8)*8]*3),indexing='ij'),axis=-1)
    spec=np.fft.fftn(d)/512
    spec[(np.abs(k)==4).any(axis=-1)]=0
    spec[0,0,0]=0
    mask=np.abs(spec)>1e-9
    modes=k[mask]
    coef=spec[mask]*np.exp(-1j*np.pi*modes.sum(axis=1)/8)
    assert len(coef)>0
    energy=np.sum(abs(coef)**2/np.sum((2*np.pi*modes)**2,axis=1))
    print('continuum_mean_square',energy,'mode_count',len(coef))
    for side in (8,16,32):
        q=(np.arange(side)+.5)/side
        xyz=np.stack(np.meshgrid(q,q,q,indexing='ij'),axis=-1)
        phase=np.exp(2j*np.pi*xyz.reshape(-1,3)@modes.T)*coef
        g=phase@(1j*modes/(2*np.pi*(modes**2).sum(axis=1)[:,None]))
        assert np.max(abs(g.imag))<1e-12
        means=(phase@np.sinc(modes/side).prod(axis=1)).real.reshape((side,)*3)
        if side==8:
            print('input_rms',np.std(d),'removed_rms',np.std(d-phase.sum(axis=1).real.reshape(d.shape)))
            assert np.std(d-phase.sum(axis=1).real.reshape(d.shape))<1.e-6*np.std(d)
        else:
            np.testing.assert_allclose(means.reshape(side//2,2,side//2,2,side//2,2).mean((1,3,5)),old,atol=1e-13)
        old=means
        assert np.min(means)>-1
        means.ravel(order='F').astype('<f8').tofile(f'delta{side}.bin')
        np.savez(f'exact{side}.npz',force=g.real.reshape(xyz.shape),delta=means,energy=energy)

if __name__=='__main__':
    generate()
    build(Path(sys.argv[1]),("     if(ilevel==levelmin) call diag_check_nan('post_rho')","""
     block
       integer :: ii,jj,g,c,u,n,ixyz(3),bits(3)
       real(dp),allocatable :: wave(:,:,:)
       character(len=40) :: fname
       if(ncpu/=1.or.ilevel<3.or.ilevel>5.or.abs(rho_tot-1._dp)>1.e-6_dp)error stop 91
       n=2**ilevel
       allocate(wave(0:n-1,0:n-1,0:n-1))
       write(fname,'("../delta",I0,".bin")')n
       open(newunit=u,file=trim(fname),access='stream',form='unformatted',status='old')
       read(u)wave
       close(u)
       do ii=1,active(ilevel)%ngrid
          g=active(ilevel)%igrid(ii)
          do jj=1,8
             c=ICELL_OF(g,jj)
             bits=[ibits(jj-1,0,1),ibits(jj-1,1,1),ibits(jj-1,2,1)]
             ixyz=modulo(nint(xg(g,1:3)*n)-1+bits,n)
             rho(c)=rho_tot+wave(ixyz(1),ixyz(2),ixyz(3))
          enddo
       enddo
       deallocate(wave)
     end block
"""))
