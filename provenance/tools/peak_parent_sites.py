"""Freeze two peak samples before comparing gas evolution at fixed sites."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn, irfftn
from scipy.io import FortranFile
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree

from g434_matched_density import grafic_density, snapshot_density
from peak_l13_matter import cic
from peak_parent_pair import read

N=256
f=np.rint(N*np.fft.fftfreq(N)).astype(int)
s=f[:,None,None]**2+f[None,:,None]**2+np.arange(N//2+1)**2
kernel=((s>=16)&(s<=112**2))*np.exp(-.5*(2*np.pi/N)**2*s)

def filtered(d):
    return irfftn(rfftn(d)*kernel)

def total(folder,gas,meta):
    # Same cell-centre convention as peak_l13_matter, full unigrid.
    box=N*meta['cell_mpc']*meta['h0']/100
    np.testing.assert_allclose(box,100.,rtol=2e-6)
    fb=meta['omega_b']/meta['omega_m']
    assert 0<fb<1
    with FortranFile(folder/'ic_deltab','r') as stream:
        raw=stream.read_record(np.uint8)
    displacements=[]
    for axis in 'xyz':
        with FortranFile(folder/('ic_posc'+axis),'r') as stream:
            np.testing.assert_array_equal(raw,stream.read_record(np.uint8))
            a=np.stack([stream.read_reals('<f4') for _ in range(N)])
            assert a.shape==(N,N*N) and np.isfinite(a).all()
            displacements.append(a)
    dm=np.zeros_like(gas)
    yy,xx=np.indices((N,N))
    for z in range(N):
        xyz=np.stack([xx,yy,np.full_like(xx,z)],axis=-1).reshape(-1,3)
        shift=np.column_stack([a[z] for a in displacements])
        cic(dm,xyz+N*(shift.astype(float)/box).astype(np.float32).astype(float))
    np.testing.assert_allclose(dm.sum(),N**3,atol=1e-6,rtol=0)
    return fb*gas+(1-fb)*(dm-1)

def main(mode):
    case=read('selection.json')['cases'][0]
    assert case['seed']==0
    q,l=[Path('music')/k/'ics/level_008' for k in 'ql']
    gas,meta={},{}
    for k,folder in zip('ql',(q,l)):
        gas[k],meta[k]=grafic_density(folder/'ic_deltab')
    for attr in ('origin_mpc','aexp','cell_mpc','h0'):
        np.testing.assert_equal(meta['q'][attr],meta['l'][attr])
    np.testing.assert_allclose(meta['q']['omega_m'],meta['q']['omega_b'],rtol=2e-6)
    if mode=='freeze':
        u={'q':filtered(gas['q']),'l':filtered(total(l,gas['l'],meta['l']))}
        sites={}
        for k,d in u.items():
            d/=d.std()
            sites[k]=np.argwhere((d>=2)&(d==maximum_filter(d,3,mode='wrap')))
        np.testing.assert_array_equal(sites['q'],case['sites'])
        rng=np.random.default_rng(20261218)
        sites['random']=np.column_stack(np.unravel_index(rng.choice(N**3,8192,replace=False),(N,)*3))
        np.savez('sites.npz',**sites)
        result={}
        for k,c in sites.items():
            row=result[k]=dict(count=len(c))
            for j,d in u.items():
                sample=d[tuple(c.T)]
                dist=cKDTree(sites[j],boxsize=N).query(c)[0]
                row[j]=dict(median_sigma=np.median(sample),above_two=int(sum(sample>=2)),
                            same_peak=int(sum(dist==0)),within_six=int(sum(dist<=6)),
                            median_distance_cells=np.median(dist))
        return result
    assert mode=='evolve'
    sites=dict(np.load('sites.npz',allow_pickle=False))
    np.testing.assert_array_equal(sites['q'],case['sites'])
    out={}
    time=[]
    samples={}
    for k in 'qln':
        start='q' if k=='n' else k
        d,m=snapshot_density(Path(k+'.h5'))
        report=read(k+'.json')
        assert m==report['saved'] and np.isfinite(d).all() and d.min()>-1
        assert .020<=m['aexp']<.021 and report['sites_xyz']==case['sites']
        np.testing.assert_allclose(d[tuple(sites['q'].T)],report['final']['contrast'],atol=1e-15)
        time.append(m['aexp'])
        for band,op in [('full',lambda a:gaussian_filter(a,1.,mode='wrap')),('short',filtered)]:
            delta=op(d-gas[start])
            for group,coords in sites.items():
                samples[group,band,k]=delta[tuple(coords.T)]
    np.testing.assert_allclose(time,time[0],rtol=1e-10,atol=0)
    out['aexp']=time[0]
    for group,coords in sites.items():
        row=out[group]=dict(count=len(coords))
        for band in ('full','short'):
            q,l,n=[samples[group,band,k] for k in 'qln']
            record=row[band]=dict(opposite_ql=int(sum(q*l<0)))
            for k,x in [('q',q),('l',l),('n',n),('q_minus_n',q-n)]:
                record[k]=dict(positive=int(sum(x>0)),p16_50_84=np.percentile(x,[16,50,84]).tolist())
    np.savez('changes.npz',**{'_'.join(k):v for k,v in samples.items()})
    return out

print(json.dumps(main(sys.argv[1]),indent=2,allow_nan=False))
