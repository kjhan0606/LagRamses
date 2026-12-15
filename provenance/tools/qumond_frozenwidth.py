"""Mass-conserving periodic top hats and frozen-source QUMOND on uniform grids."""
from itertools import product
from pathlib import Path
import sys
import numpy as np
from qumond_remap_fft import uniform,owner
from qumond_timefields import save,close,norm


def deposit(p,n,w):
    # A translated integer-width cube is a trilinear mixture of eight integer cubes.
    lo=p[:,4:7]*n-w/2
    floor=np.floor(lo).astype(int)
    frac=lo-floor
    rho=np.zeros((n,)*3)
    for offset in product((0,1),repeat=3):
        weight=np.where(offset,frac,1-frac).prod(1)
        np.add.at(rho,tuple(((floor+offset)%n).T),p[:,3]*weight)
    for axis in range(3):
        out=rho.copy()
        length=1
        while length<w:
            out+=np.roll(out,length,axis=axis)
            length*=2
        assert length==w
        rho=out
    rho*=(n/w)**3
    close(rho.mean(),p[:,3].sum(),rtol=1e-12,atol=0)
    return rho


def run(folder,n):
    with (folder/'composite_epoch_00028_leaf.tsv').open() as f:
        c,a0,*ext=map(float,next(f).split()[2:])
        assert not any(ext)
        scale=float(next(f).split()[2])
        epoch=next(f)
        mesh=np.loadtxt(f)
    mesh=mesh[np.argsort(mesh[:,0])]
    kicks=np.loadtxt(folder/'gravity_kicks_00014.tsv')
    k=kicks[kicks[:,0]==0]
    k=k[np.argsort(k[:,1])]
    np.testing.assert_array_equal(k[:,1:3],mesh[:,:2])
    close(k[:,6:9],mesh[:,10:13],atol=1e-13,rtol=1e-10)
    gas=k[:,3]
    def particles(tag):
        with (folder/f'{tag}_epoch_00028.tsv').open() as f:
            assert float(next(f).split()[2])==.125 and next(f)==epoch
            return np.loadtxt(f,ndmin=2)
    stars=particles('particles')
    sinks=particles('sinks')
    assert len(stars)==107952 and len(sinks)==1
    p=np.vstack((stars,sinks))
    assert np.all(p[:,3]>0)
    ids=owner(mesh,n)
    count=(n*mesh[:,5])**3
    side=n//16
    sl=(slice(n//2,n//2+side),)*3
    bits=list(product((0,1),repeat=3))
    results=[]
    vectors=[]
    for length in (32,16,8,4,2,1):
        w=length*(n//256)
        cloud=deposit(p,n,w)
        if length==32:
            mean=np.bincount(ids.ravel(),weights=cloud.ravel())/count
            delta=gas+mean-mesh[:,6]
            print('max density reproduction error',max(abs(delta)),flush=True)
            close(gas+mean,mesh[:,6],rtol=1e-11,atol=1e-12)
        deposit_mass=cloud[sl].sum()/n**3
        fields=uniform(gas[ids]+cloud,c,a0)
        for law,field in zip(('Newtonian','QUMOND'),fields):
            g=-np.stack([v[sl] for v in field],axis=-1)
            b=side//2
            vec=g.reshape(2,b,2,b,2,b,3).mean((1,3,5)).reshape(8,3)
            for j,x in enumerate(vec):
                vectors.append(dict(n=n,width=length,law=law,box=j,x=x[0],y=x[1],z=x[2]))
            if length==32:
                if law=='Newtonian':
                    refs={}
                refs[law]=(vec,g)
            v0,g0=refs[law]
            r=dict(n=n,law=law,width=length,kpc=16000*scale*w/n,
                   deposited=deposit_mass,source_mass=p[:,3].sum(),rms=norm(vec)/np.sqrt(8),
                   change=norm(vec-v0)/norm(v0),local=norm(g-g0)/norm(g0))
            results.append(r)
            print(law,length,r['change'],r['local'],r['deposited'],flush=True)
        del fields,cloud
    save('widths.csv',results)
    save('vectors.csv',vectors)


if __name__=='__main__':
    run(Path(sys.argv[1]),int(sys.argv[2]))
