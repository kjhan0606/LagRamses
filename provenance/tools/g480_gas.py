"""Gas response with and without odd forcing above order three."""
import sys,json
from pathlib import Path
from multiprocessing import get_context
import numpy as np
from scipy.special import roots_legendre
from ngc1744_annulus import (K,R,S,profile,forces,dm_v2,evolve,beam_weights,
                              covariance,gas_pair,save,map_coordinates,M_PER_KPC)
from g480_shot import read,W,G
from ngc1744_pattern import phi,unit

def distortion(case,report,r):
    path = Path('provenance/results/g480_asym_1760528/g480_asym_1760528')
    def pick(v):
        return v['case']==case and v['model']=='P1P3' and v['step']=='0.25' and v['decline']=='1' and v['option']=='fine'
    rows = [v for v in read(path/'profiles.csv') if pick(v)]
    ref, = [v for v in read(path/'fits.csv') if pick(v)]
    grid,a,b = (np.array([float(v[k]) for v in rows]) for k in ('r_kpc','a','b'))
    assert len(grid)==73
    m,rs,c = (report[k] for k in ('m200_msun','r200_kpc','c200'))
    rs /= c
    edge = np.unique(np.r_[grid,r])
    t,w = roots_legendre(12)
    h = np.diff(edge)[:,None]/2
    s = (edge[:-1,None]+h*(1+t)).ravel()
    dm = m*s/(s+rs)**2/(np.log1p(c)-c/(1+c))*(h*w).ravel()
    x = s[None,:]/r[:,None]
    # P3(cos theta) = (3 cos theta + 5 cos 3 theta)/8.
    field = {k:np.zeros((2,len(r)),complex) for k in (1,3)}
    for l,y,parts in [(1,a,[(1,1.)]),(3,b,[(1,.375),(3,.625)])]:
        weight = np.interp(s,grid,y)*dm*G*M_PER_KPC/1e6/(2*l+1)
        radial = (np.where(x<1,l+1.,-float(l))*np.where(x<1,x**l,x**(-l-1)))@weight/r**2
        depth = np.where(x<1,x**l,x**(-l-1))@weight/r**2
        for k,fac in parts:
            field[k][0] -= fac*radial
            field[k][1] += 1j*fac*k*depth
    inward = -sum(v[0].real*2*np.cos(k*np.arange(-5,6)*np.pi/32).mean() for k,v in field.items())
    np.testing.assert_allclose(W@np.interp(R*K,r,inward)*1e19/M_PER_KPC,
                               [float(ref[k]) for k in ('gap152','gap168')],atol=1e-7)
    return field

def modes(plane,rep,a):
    t = np.arange(512)*np.pi/256
    x,y = np.cos(t),np.sin(t)
    n = rep['mesh']
    idx = a[:,None]*K*np.stack((x,y))[:,None,:]*n/rep['box_kpc']+(n-1)/2
    gx,gy = np.stack([map_coordinates(v,idx,order=1,cval=np.nan) for v in plane])*M_PER_KPC/1e6
    g = np.stack((gx*x+gy*y,gy*x-gx*y))
    mono,even = forces(plane,rep,a)
    out = {m:2*(g*np.exp(-1j*m*t)).mean(2) for m in range(1,12)}
    for m,v in even.items():
        np.testing.assert_allclose(out[m],v)
    return mono,out

def task(job,capture=None):
    base,beam,case,da,pattern = job
    root = base/'ngc1744_centre_grids_1751504/products/fine'/case
    tracer = base/'ngc1744_disc_1751472/measured/r00_t00.npz'
    report = json.loads((root/'fields/report.json').read_text())
    gas_pair(root/'source/sources.json',tracer,report)
    with np.load(tracer) as z:
        initial = profile(np.column_stack((z['major_arcsec'],z['minor_arcsec'])),z['hi_msun'])
    a = np.arange(64.,257.,da)
    n = 256//da
    theta = np.arange(n)*2*np.pi/n
    pos = a[:,None,None]*np.stack((np.cos(theta),np.sin(theta)),1)
    cov, = [covariance(v) for v in json.loads(beam.read_text())['maps'] if v['configuration']=='r10_t00']
    B,ok = beam_weights(pos.reshape(-1,2),np.repeat(a,n),R[:,None,None]*unit,cov)
    assert ok.all()
    if capture is not None:
        capture.prepare(pos,a,n,cov)
    store = []
    def project(u,v):
        d = store.pop()
        los = S*(u*np.sin(theta)+v*np.cos(theta))
        if capture is not None:
            capture.record(law,high,d,los)
        raw = los[np.searchsorted(a,R),::n//64]
        live = ((B@(d*los).ravel())/(B@d.ravel())).reshape(6,64)
        both = np.stack([raw,live])
        return W@(both+np.roll(both,32,axis=-1))
    info = dict(case=case,da=da,pattern=pattern)
    data,checks,results = {},[],[]
    extra = distortion(case,report,a*K)
    for law,key in [('q','resolved_qumond'),('h','resolved_newton')]:
        with np.load(root/'fields/planes.npz') as z:
            mono,F = modes(z[key],report,a)
        halo = np.zeros_like(a)
        if law=='h':
            halo = dm_v2(a*K,report['m200_msun'],report['r200_kpc'],report['c200'])
            for m in extra:
                F[m] += extra[m]
        for high in (0,1):
            applied = {k:v for k,v in F.items() if high or k<=3 or k%2==0}
            for b,check in evolve(a,n,mono,applied,halo,initial,1.,6,True,min_steps=96//da,
                                   KPC=K,SINE=S,RINGS=R,density_observer=store.append,projector=project,
                                   pattern=pattern,damping=0.):
                assert np.isfinite(b).all() and check['min_fraction']>0
                assert max(abs(check[k]) for k in ('mass_error','angular_error'))<1e-10
                data[law,high,check['myr']] = b
                checks.append(dict(**info,law=law,high=high,**check))
            assert not store
    for age in range(10,61,10):
        low,full = [data['q',k,age]-data['h',k,age] for k in (0,1)]
        for tag,b in [('low',low),('full',full),('increment',full-low)]:
            for label,v in zip(('raw','beam'),b):
                ft = np.fft.rfft(v)/64
                ft[:,:6] = 0
                rest = np.fft.irfft(ft*64,n=64)
                def rms(z):
                    return np.sqrt(np.mean(z*z))
                np.testing.assert_allclose(rms(v)**2,rms(rest)**2+rms(v-rest)**2,atol=1e-10)
                results.append(dict(**info,myr=age,tag=tag,view=label,rms=rms(v),high_rms=rms(rest),
                                    **{f'v{i}':x for i,x in enumerate(v[:,:32].ravel())}))
    return checks,results

def main(base,beam):
    jobs = [(base,beam,c,d,p) for c in 'AC' for d in (2,1) for p in (0,10,20)]
    with get_context('spawn').Pool(4) as pool:
        batches = pool.map(task,jobs,chunksize=1)
    checks,rows = [[v for batch in batches for v in batch[i]] for i in range(2)]
    assert len(checks)==288 and len(rows)==432
    save(Path('checks.csv'),checks)
    save(Path('responses.csv'),rows)
    print('minimum density fraction',min(v['min_fraction'] for v in checks))
    for age in (10,30,60):
        for tag in ('low','full','increment'):
            for view in ('raw','beam'):
                sub = [v for v in rows if v['myr']==age and v['tag']==tag and v['view']==view]
                coarse,fine = [[v for v in sub if v['da']==d] for d in (2,1)]
                def vec(data):
                    return np.array([[v[f'v{i}'] for i in range(64)] for v in data])
                shifts = np.sqrt(np.mean((vec(coarse)-vec(fine))**2,axis=1))
                print(age,tag,view,'all/high/mesh median',*[round(float(np.median(x)),6) for x in
                      ([v['rms'] for v in fine],[v['high_rms'] for v in fine],shifts)])

if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
