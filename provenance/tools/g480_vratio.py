"""Mode-by-mode two-fluid transfer ratios on the periodic Group 480 base."""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.fft import rfftn
from scipy.interpolate import CubicSpline
from lcdm_g434_trace_density import grid


def run(fluid,dmo):
    fb = .0493017/.315
    table = np.loadtxt(fluid/'transfer_z49.dat')
    n = 256
    freq = np.rint(np.fft.fftfreq(n)*n).astype(int)
    norm2 = freq[:,None,None]**2+freq[None,:,None]**2+np.arange(129)[None,None,:]**2
    use = (norm2>0)&(norm2<128**2)
    z,y,x = np.where(use)
    radii,index = np.unique(norm2[use],return_inverse=True)
    k = np.sqrt(radii)*2*np.pi/25
    edges = np.array([1,4,8,16,32,64,96,128])
    band = np.searchsorted(edges**2,norm2[use],side='right')-1
    weight = np.where(x>0,2.,1.)
    def sums(v):
        return np.bincount(band,weights=weight*v)
    count = sums(1.)
    assert count[0]==250
    def field(root,name):
        values,origin = grid(root/'ics/level_008'/name,49,8)
        assert values.shape==(n,n,n) and not origin.any()
        return rfftn(values.astype(float),workers=1)[use]
    def tf(values):
        positive = values.min()>0
        spline = CubicSpline(np.log(table[:,0]),np.log(values) if positive else values,
                             bc_type='natural',extrapolate=False)
        v = spline(np.log(k))
        assert np.isfinite(v).all()
        return np.exp(v) if positive else v
    tb,tc,tm = [tf(table[:,j]) for j in (2,1,6)]
    vb,vc = [tf(table[:,j]) for j in (11,10)]
    vm = tf(fb*table[:,11]+(1-fb)*table[:,10])
    totals = {}
    def add(label,actual,pred):
        a = sums(abs(actual)**2)
        b = sums(abs(pred)**2)
        cross = sums((actual*pred.conj()).real)
        error = sums(abs(actual-pred)**2)
        totals[label] = totals.get(label,0)+np.array([a,b,cross,error])
    db = field(fluid,'ic_deltab')
    dm = field(dmo,'ic_deltab')
    add('gas_density',db,dm*(tb/tm)[index])
    add('gas_density_equal_total',db,dm)
    dc = np.zeros_like(db)
    dt = np.zeros_like(dm)
    for axis,num in zip('xyz',[x,freq[y],freq[z]]):
        factor = -1j*(2*np.pi/25)*num
        dc += factor*field(fluid,'ic_posc'+axis)
        dt += factor*field(dmo,'ic_posc'+axis)
        b = field(fluid,'ic_velb'+axis)
        c = field(fluid,'ic_velc'+axis)
        t = field(dmo,'ic_velc'+axis)
        add('gas_velocity',b,t*(vb/vm)[index])
        add('cdm_velocity',c,t*(vc/vm)[index])
        add('weighted_velocity',fb*b+(1-fb)*c,t)
        add('relative_velocity',b-c,t*((vb-vc)/vm)[index])
        add('velocity_ratio',b,c*(vb/vc)[index])
        add('velocity_equal',b,c)
    add('cdm_displacement_divergence',dc,dt*(tc/tm)[index])
    add('density_ratio',db,dc*(tb/tc)[index])
    add('dmo_displacement_divergence',dt,dm)
    with open('shells.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('field from_mode to_exclusive modes gain coherence rms_error_over_observed'.split())
        for label,(a,b,c,d) in totals.items():
            assert np.isfinite([a,b,c,d]).all() and min(a)>0 and min(b)>0
            np.testing.assert_allclose((a+b-2*c)/a,d/a,atol=1e-11)
            for i in range(len(count)):
                out.writerow([label,edges[i],edges[i+1],int(count[i]),c[i]/b[i],
                              c[i]/np.sqrt(a[i]*b[i]),np.sqrt(d[i]/a[i])])


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
