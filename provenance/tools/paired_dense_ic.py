"""Reconstruct the common z49 gas input from the dense GR baryon transfer."""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.fft import irfftn
from paired_parent_ic import average, store, support, N, BOX
from qumond_noise_replay import noise, prediction
from qumond_parent_spectra import spline


def make(base,cutoff=7,level=None):
    levels={7:(4,5,6),15:(5,6)}[cutoff]
    if level is not None:
        if (cutoff,level,N)!=(15,7,256):
            raise ValueError("Only the 128/256 extension at cutoff 15 is supported")
        levels=(level,)
    summary={"cutoff":cutoff,"fields":{}}
    archive = base/'initial_conditions/qumond_lcdm_grafic_z49_n256_1260246'
    analysis = base/'analysis'
    src = analysis/'parent_signs_1759162'
    norm = json.loads((src/'normalization.json').read_text())
    ref, cfg = norm['reference'], norm['qumond_baryon_only_gr']
    mask, wave, k, w = support(N, BOX, cutoff=cutoff)
    summary["signed_modes"]=int(w.sum())
    assert w.sum()=={7:1418,15:14146}[cutoff] and ref['z']==49 and cfg['omega_m']==.0493017
    white = noise(archive/'work_qumond/wnoise_0008.bin', mask, N)
    j2 = np.rint((k*BOX/(2*np.pi))**2).astype(int)
    raw = np.loadtxt(analysis/'q_camb_full_l10_k102400_1272226/dense_transfer.dat',usecols=(0,2,11))
    td, tv = [spline(raw,i,k) for i in (1,2)]
    with np.load(src/'radial.npz') as stats:
        idx = np.searchsorted(stats['radius2'],j2)
        np.testing.assert_array_equal(stats['radius2'][idx],j2)
        np.testing.assert_allclose([td,tv],stats['dense102'][:,idx],rtol=1.e-8,
                                   atol=1.e-15*np.max(abs(td)))
        np.testing.assert_allclose(np.bincount(j2,w*abs(white)**2)[np.unique(j2)],
                                   stats['noise_weight'][np.unique(idx)],rtol=1.e-12)
    cases = dict()
    for lev in levels:
        n = 2**lev
        for l in (lev,lev+1):
            path = Path(str(lev))/f'ic{l}'
            path.mkdir(parents=True)
            m = 2**l
            grid = np.zeros((m,)*3)
            if l==lev:
                grid[3*n//8:5*n//8,3*n//8:5*n//8,3*n//8:5*n//8] = 1
            cases[str(path)] = {'map':store(path/'ic_refmap',grid,cfg['omega_m'])}
    speed = cfg['target_vfact_km_s_per_Mpc_h']
    np.testing.assert_allclose(speed, cfg['camb_H_km_s_Mpc']/50/ref['h'], rtol=1.e-12)
    for name,coeff in prediction(white,k,wave,td,tv,ref['force_pnorm'],ref['n_s'],speed,BOX):
        if cutoff==15:
            long=j2<=49
            np.testing.assert_equal(w[long].sum(),1418)
            full=np.sqrt(w[~long]@abs(coeff[~long])**2)
            low=np.sqrt(w[long]@abs(coeff[long])**2)
            summary["fields"][name]=dict(long=low,added=full,ratio=full/low)
        # Independent block restriction of the full complex seed, before rounding.
        raw_fft=np.zeros(mask.shape,complex)
        raw_fft[mask]=coeff
        data=irfftn(raw_fft,s=(N,N,N),norm='forward',workers=1)
        np.testing.assert_allclose(np.mean(data**2),w@(abs(coeff)**2),rtol=5.e-13)
        for l in range(levels[0],levels[-1]+2):
            n=2**l
            q=N//n
            direct=data.reshape(n,q,n,q,n,q).mean(axis=(1,3,5))
            cube=average(coeff,wave,N,n,cutoff=cutoff)
            err=np.linalg.norm(direct-cube)/np.linalg.norm(direct)
            if err>1.e-12 or (name=='ic_deltab' and cube.min()<=-0.9):
                raise ValueError('Restriction or gas density failed')
            for lev in levels:
                if l not in (lev,lev+1):
                    continue
                path=Path(str(lev))/f'ic{l}'
                if cutoff==15 and level is None:
                    # The unrounded low-mode part must reproduce all earlier IC files exactly
                    # after the same restriction and float conversion.
                    short=average(coeff[long],wave[:,long],N,n)
                    from scipy.io import FortranFile
                    with FortranFile(base/'runs/paired_dense_1759177'/path/name,"r") as stream:
                        stream.read_record("u1")
                        for plane in short:
                            np.testing.assert_array_equal(stream.read_reals("<f4"),plane.astype("<f4").ravel())
                cases[str(path)][name]=dict(store(path/name,cube,cfg['omega_m']),block_error=err)
    Path("sphere.txt").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    Path('dense.json').write_text(json.dumps(cases,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    make(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 7,
         int(sys.argv[3]) if len(sys.argv)>3 else None)
