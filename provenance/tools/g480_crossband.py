"""Compare common L8 modes on identical traced sites across L11/L12 zooms."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from scipy.fft import rfftn,irfftn
from lcdm_g434_trace_density import grid


def main(low,high):
    n = 256
    m = np.rint(np.fft.fftfreq(n)*n).astype(int)
    r2 = m[:,None,None]**2+m[None,:,None]**2+np.arange(129)[None,None,:]**2
    q = [2*np.pi*v/n for v in (np.arange(129)[None,None,:],m[None,:,None],m[:,None,None])]
    den = sum(4*np.sin(v/2)**2*(1+np.sin(v/2)**2/3) for v in q)
    den[0,0,0] = 1
    response = sum(v*(8*np.sin(v)-np.sin(2*v))/6 for v in q)/den
    def load(root):
        geom = json.loads((root/'forecast.json').read_text())
        coords = (np.floor(256*np.loadtxt(root/'points.txt')).astype(int)+geom['shift'])%n
        def field(name):
            a,o = grid(root/'ics/level_008'/name,49,8)
            assert a.shape==(n,n,n) and not o.any()
            return rfftn(a.astype(float),workers=1)
        div = sum(-1j*v*n/25*field('ic_posc'+axis) for axis,v in zip('xyz',q))
        return coords,field('ic_deltab'),div
    x,d,u = load(low)
    y,e,v = load(high)
    np.testing.assert_array_equal(x,y)
    assert len(x)==len(np.unique(x,axis=0))==2930
    sites = tuple(x.T[::-1])
    with open('provenance/results/g480_traceband_1763044/zones.csv') as f:
        refs = [r for r in csv.DictReader(f) if r['zone']=='trace']
    assert len(refs)==7
    with open('trace.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('start end_exclusive field rms11 rms12 cosine rms_change_over_11 discrepancy11 discrepancy12'.split())
        for ref in refs:
            lo,hi = int(ref['start']),int(ref['end_exclusive'])
            keep = (lo**2<=r2)&(r2<hi**2)
            def real(a):
                return irfftn(np.where(keep,a,0),workers=1)[sites]
            def norm(a):
                return np.sqrt(np.mean(a*a))
            a,b = real(u),real(v)
            f,g = a-real(response*d),b-real(response*e)
            r,s = norm(f)/norm(a),norm(g)/norm(b)
            np.testing.assert_allclose(r,float(ref['local_ratio']),rtol=1e-8)
            for k,t,w in [('density',real(d),real(e)),('divergence',a,b),('residual',f,g)]:
                assert np.isfinite([t,w]).all() and min(norm(t),norm(w))>0
                out.writerow([lo,hi,k,norm(t),norm(w),np.mean(t*w)/norm(t)/norm(w),
                              norm(t-w)/norm(t),r,s])


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
