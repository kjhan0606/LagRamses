"""Locate the previously measured coarse-grid discrepancy in real space."""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.fft import rfftn,irfftn
from lcdm_g434_trace_density import grid


def run(root,partition=None):
    n = 256
    def read(name):
        v,o = grid(root/'ics/level_008'/name,49,8)
        assert v.shape==(n,n,n) and not o.any()
        return v
    mask = read('ic_refmap')
    assert np.all((mask==0)|(mask==1)) and mask.sum()==25857
    def expand(a):
        for axis in range(3):
            a = a|np.roll(a,1,axis)|np.roll(a,-1,axis)
        return a
    inside = mask==1
    outside = ~inside
    for i in range(2):
        outside = expand(outside)
    zones = np.where(inside,np.where(outside,1,0),4)
    a = inside
    for j in range(1,9):
        a = expand(a)
        if j in (2,8):
            zones[(zones==4)&a] = 2 if j==2 else 3
    labels = ('inside_gt2','inside_1_2','outside_1_2','outside_3_8','outside_gt8')
    if partition is not None:
        zones,labels = partition(root,inside)
    key = zones.ravel()
    count = np.bincount(key)
    assert count.sum()==n**3 and min(count)>0
    m = np.rint(np.fft.fftfreq(n)*n).astype(int)
    r2 = m[:,None,None]**2+m[None,:,None]**2+np.arange(129)[None,None,:]**2
    d = rfftn(read('ic_deltab').astype(float),workers=1)
    measured = np.zeros_like(d)
    num = np.zeros(d.shape)
    den = np.zeros(d.shape)
    for axis,index in zip('xyz',(np.arange(129)[None,None,:],m[None,:,None],m[:,None,None])):
        q = 2*np.pi*index/n
        measured -= 1j*q*(n/25)*rfftn(read('ic_posc'+axis).astype(float),workers=1)
        num += q*(8*np.sin(q)-np.sin(2*q))/6
        s = np.sin(q/2)**2
        den += 4*s*(1+s/3)
    den[0,0,0] = 1
    residual = measured-d*(num/den)
    with open('provenance/results/g480_symbol_1763009/response.csv') as f:
        refs = [r for r in csv.DictReader(f) if r['operator']=='fourth']
    assert len(refs)==7
    with open('zones.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('start end_exclusive zone cells volume_fraction residual_fraction rms_error rms_measured local_ratio'.split())
        for ref in refs:
            lo,hi = int(ref['start']),int(ref['end_exclusive'])
            keep = (lo**2<=r2)&(r2<hi**2)
            def energy(v):
                real = irfftn(np.where(keep,v,0),workers=1)
                return np.bincount(key,weights=real.ravel()**2)
            e,p = energy(residual),energy(measured)
            np.testing.assert_allclose(np.sqrt(e.sum()/p.sum()),float(ref['error_over_measured']),rtol=1e-8)
            for j,label in enumerate(labels):
                out.writerow([lo,hi,label,count[j],count[j]/n**3,e[j]/e.sum(),
                              np.sqrt(e[j]/count[j]),np.sqrt(p[j]/count[j]),np.sqrt(e[j]/p[j])])


if __name__=='__main__':
    run(Path(sys.argv[1]))
