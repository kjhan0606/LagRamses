"""Reproduce the even-force screen on LVHIS aperture triples across discs."""
from pathlib import Path
from itertools import product
import sys
import numpy as np
from lvhis_na import save
from ngc2403_cpu512_radial_holdout import empirical_rar

def profiles(folder,source,ic):
    with np.load(folder/'fields.npz') as data:
        r = data['radius_arcsec']
        if ic:
            np.testing.assert_array_equal(r,[[88,168,248],[104,184,264]])
        else:
            np.testing.assert_array_equal(r,np.arange(120,537,16))
        for o,m in product(['S4G','LVHIS'],[.5,.7]):
            tag = f'{o}_{m}_'
            def field(k):
                z = data[tag+k]
                if ic:
                    return z
                return z[np.arange(7,20)[:,None]+np.array([-7,0,7])]
            b,q,br,qr,h = [field(k) for k in (['b','q','br','qr','h'] if ic else
                                               ['raw_g','raw_q','relative_g','relative_q','raw_halo'])]
            radii = r if ic else r[np.arange(7,20)[:,None]+np.array([-7,0,7])]
            assert b.shape==q.shape==(len(radii),3,2,11)
            for u,v in [(b,br),(q,qr)]:
                np.testing.assert_allclose(u.sum(axis=2),v.sum(axis=2),atol=1e-24,rtol=1e-10)
            for rad,g,p,extra in zip(radii,b.mean((2,3)),q.mean((2,3)),h,strict=True):
                assert np.all(g>0) and np.all(p>0) and np.all(extra>0)
                a,t,c = np.log(rad)
                w = np.array([(t-c)/(c-a),1,(a-t)/(c-a)])
                yield dict(source=source,origin=o,ml=m,mid=rad[1],left=np.log10(g[0]),
                           centre=np.log10(g[1]),right=np.log10(g[2]),
                           local=w@np.log10(p/empirical_rar(g)),nfw=w@np.log10(p/(g+extra)))

def main(paths):
    ng = list(profiles(paths[0],'300',False))+list(profiles(paths[1],'421.3',False))
    ic = [v for src,path in zip(['coarse','fine','box','centre_sample'],paths[2:],strict=True)
          for v in profiles(path,src,True)]
    assert len(ic)==32 and len(ng)==104
    save('profiles.csv',ic+ng)
    pairs = []
    for scope in ('nominal','origins','all'):
        def keep(v):
            if scope=='all':
                return True
            return (v['source'] in ('fine','421.3') and v['ml']==.5
                    and (scope=='origins' or v['origin']=='S4G'))
        def select(obs,mid):
            return np.array([[v[k] for k in ('left','centre','right','local','nfw')]
                             for v in obs if v['mid']==mid and keep(v)])
        group = []
        for i,j in product([168,184],range(232,425,16)):
            d = select(ic,i)[:,None,:]-select(ng,j)[None,:,:]
            group.append(dict(scope=scope,ic_mid=i,ngc_mid=j,mid_dex=np.max(abs(d[:,:,1])),
                              gap=np.max(abs(d[:,:,:3])),local_lo=d[:,:,3].min(),
                              local_hi=d[:,:,3].max(),nfw_lo=d[:,:,4].min(),nfw_hi=d[:,:,4].max()))
        print(scope,len(group),sum(row['mid_dex']<=.05 for row in group),
              sum(row['gap']<=.05 for row in group),min(group,key=lambda row:row['gap']))
        pairs.extend(group)
    save('pairs.csv',pairs)

if __name__=='__main__':
    main(list(map(Path,sys.argv[1:])))
