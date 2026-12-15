"""Matched uniform particle-mesh experiments on the G480 CIC realizations."""
from pathlib import Path
import numpy as np
from scipy.fft import rfftn, irfftn
from g480_cic import R, RAYS, BITS, BOX, Rotation, sample, cic, read, write
from g480_shot import G, W

def solve(count,dx):
    n = len(count)
    eig = 4*np.sin(np.pi*np.arange(n)/n)**2
    denom = eig[:,None,None]+eig[None,:,None]+eig[None,None,:n//2+1]
    denom[0,0,0] = 1.
    spec = rfftn(count,workers=4,overwrite_x=True)
    spec[0,0,0] = 0.
    spec /= denom
    spec *= -4*np.pi/dx
    return irfftn(spec,workers=4,overwrite_x=True)

def inward(phi,points,unit,dx):
    base = np.floor(points-.5).astype(int)
    frac = points-.5-base
    idx = base[...,None,:]+BITS
    assert idx.min()>=2 and idx.max()<len(phi)-2
    weights = np.where(BITS,frac[...,None,:],1-frac[...,None,:]).prod(axis=-1)
    np.testing.assert_allclose(weights.sum(-1),1,atol=1e-14)
    result = np.zeros_like(points[...,0])
    for j,e in enumerate(np.eye(3,dtype=int)):
        def at(k):
            return phi[tuple(np.moveaxis(idx+k*e,-1,0))]
        grad = (8*(at(1)-at(-1))-(at(2)-at(-2)))/(12*dx)
        result += (grad*weights).sum(-1)*unit[...,j]
    return result

def test():
    n,dx = 32,.31
    k = 2*np.pi/n
    x = np.arange(n)
    wave = np.cos(k*x)[:,None,None]*np.ones((1,n,n))
    p = solve(wave.copy()+2,dx)
    amp = -4*np.pi/dx/(4*np.sin(k/2)**2)
    np.testing.assert_allclose(p,amp*wave,atol=1e-11)
    t = np.array([[8.5,11.5,10.5]])
    g = inward(p,t,np.array([[1.,0,0]]),dx)
    np.testing.assert_allclose(g,-amp*(8*np.sin(k)-np.sin(2*k))/(6*dx))
    q = solve(cic(np.array([[16.5]*3]),32),dx)
    r = np.array([[1.,0,0],[-1.,0,0]])
    f = inward(q,16.5+4*r,r,dx)
    assert f.min()>0
    np.testing.assert_allclose(f[0],f[1],rtol=1e-12)

def one(xyz,targets,mp,level,n,phase):
    dx = BOX/2**level
    center = n//2+(phase*2**(level-15))%1
    potential = solve(cic(xyz/dx+center,n),dx)
    g = G*mp*inward(potential,targets/dx+center,targets/R[:,None,None],dx)
    odd = (g[:,::2]-g[:,1::2]).mean(1)
    return W@odd,g

def main():
    root = Path('provenance/results')
    a, = [v for v in read(root/'ngc1744_centres_1751479/products/budgets.csv') if v['case']=='A']
    m,rv,c = (float(a[k]) for k in ('m200','r200','c200'))
    row = read(root/'ngc1744_parent_1758264/products/mass.csv')[0]
    mp = float(row['m200'])/float(row['n256'])/4096
    gaps = read(root/'g480_shot_1760415/noise.csv')
    rng = np.random.default_rng(4801744)
    rows,metrics,detail = [],[],[]
    for trial in range(12):
        phase = rng.random(3)
        targets = RAYS@Rotation.random(random_state=rng).as_matrix()
        xyz = sample(rng,m,rv,c,mp)
        cases = {}
        for level in (16,17,18):
            for tag,n,p in [('base',2**(level-10),phase),('aligned',2**(level-10),np.zeros(3)),
                            ('wide',3*2**(level-11),phase)]:
                b,g = one(xyz,targets,mp,level,n,p)
                cases[level,tag] = (b,g)
                rows.append(dict(trial=trial,npart=len(xyz),level=level,box=tag,n=n,b152=b[0],b168=b[1]))
                for j,r in enumerate(R):
                    detail.append(dict(trial=trial,level=level,box=tag,r_kpc=r,
                                       **{f'g{i}':v for i,v in enumerate(g[j])}))
        for name,l,s,h,t in [('16to17',16,'base',17,'base'),('17to18',17,'base',18,'base'),
                              ('17to18wide',17,'wide',18,'wide'),('phase17',17,'base',17,'aligned'),
                              ('phase18',18,'base',18,'aligned'),('box18',18,'base',18,'wide')]:
            a1,g1 = cases[l,s]
            a2,g2 = cases[h,t]
            metrics.append(dict(trial=trial,comparison=name,d152=a2[0]-a1[0],d168=a2[1]-a1[1],
                                ray_relative_rms=np.linalg.norm(g2-g1)/np.linalg.norm(g2)))
        print('trial',trial,'complete',flush=True)
    write(Path('rays.csv'),detail)
    write(Path('bends.csv'),rows)
    write(Path('changes.csv'),metrics)
    for mid in (152,168):
        gap = np.array([float(v['gap_si']) for v in gaps if int(v['mid'])==mid and float(v['epsilon_kpc'])==.125])
        assert len(gap)==32
        print(mid,'gap range',gap.min(),gap.max(),'min abs',abs(gap).min())
        for name in sorted({v['comparison'] for v in metrics}):
            values = np.array([v['d'+str(mid)] for v in metrics if v['comparison']==name])
            assert values.shape==(12,)
            print(name,'rms',np.sqrt(np.mean(values**2)),'max abs',abs(values).max())
        for level in (16,17,18):
            b = np.array([v['b'+str(mid)] for v in rows if v['level']==level and v['box']=='base'])
            print(level,'bend RMS',np.sqrt(np.mean(b*b)))

if __name__=='__main__':
    test()
    main()
