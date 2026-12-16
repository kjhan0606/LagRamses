"""Forward response of the periodic coarse-grid displacement divergence."""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.fft import rfftn
from lcdm_g434_trace_density import grid


def run(root):
    n = 256
    m = np.rint(n*np.fft.fftfreq(n)).astype(int)
    r2 = m[:,None,None]**2+m[None,:,None]**2+np.arange(129)[None,None,:]**2
    use = (r2>0)&(r2<128**2)
    z,y,x = np.where(use)
    edges = np.array([1,4,8,16,32,64,96,128])
    band = np.searchsorted(edges**2,r2[use],side='right')-1
    weight = np.where(x>0,2.,1.)
    def sums(v):
        return np.bincount(band,weights=weight*v)
    def field(name):
        arr,o = grid(root/'ics/level_008'/name,49,8)
        assert arr.shape==(n,n,n) and not o.any()
        return rfftn(arr.astype(float),workers=1)[use]
    d = field('ic_deltab')
    measured = np.zeros_like(d)
    num2,num4,den2,den4,k2 = np.zeros((5,len(x)))
    for axis,index in zip('xyz',(x,m[y],m[z])):
        q = 2*np.pi*index/n
        measured -= 1j*q*(n/25)*field('ic_posc'+axis)
        s = np.sin(q/2)**2
        num2 += q*np.sin(q)
        num4 += q*(8*np.sin(q)-np.sin(2*q))/6
        den2 += 4*s
        den4 += 4*s*(1+s/3)
        k2 += q*q
    np.testing.assert_allclose(k2,r2[use]*(2*np.pi/n)**2)
    count = sums(1.)
    actual = sums(abs(measured)**2)
    power = sums(abs(d)**2)
    baseline = sums(abs(measured-d)**2)
    previous = Path('provenance/results/g480_vratio_1762974/shells.csv')
    with previous.open() as f:
        rows = [r for r in csv.DictReader(f) if r['field']=='dmo_displacement_divergence']
    np.testing.assert_array_equal(count,[int(r['modes']) for r in rows])
    np.testing.assert_allclose(np.sqrt(baseline/actual),
        [float(r['rms_error_over_observed']) for r in rows],rtol=1e-8,atol=1e-12)
    with open('response.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('operator start end_exclusive modes observed_gain predicted_gain error_over_grid error_over_measured residual_power_over_baseline'.split())
        gain = sums((measured*d.conj()).real)/power
        for name,num,den in [('continuum',k2,k2),('second',num2,den2),
                             ('gradient4',num4,k2),('laplace4',k2,den4),('fourth',num4,den4)]:
            predicted = d*(num/den)
            err = sums(abs(measured-predicted)**2)
            pg = sums((predicted*d.conj()).real)/power
            assert np.isfinite([err,pg,gain]).all()
            for i in range(len(count)):
                out.writerow([name,edges[i],edges[i+1],int(count[i]),gain[i],pg[i],
                              np.sqrt(err[i]/power[i]),np.sqrt(err[i]/actual[i]),err[i]/baseline[i]])


if __name__=='__main__':
    run(Path(sys.argv[1]))
