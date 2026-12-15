"""DDO 133 map transfer through gas evolution, intrinsic C1 and two spectral beams."""
from multiprocessing import get_context
from ddo133_shellcenter import (json,Path,np,sys,transfer,cov,mix_spectra,meta,folder,
    tracer,offsets,start,fit,inc,read,A,write_csv,smooth,evolve,map_coordinates,prepare,axes,INCLINATION_DEG)
from ddo133_age import DI,KPC
from ddo133_velocity import grid
from ddo133_parity import modes

MAPS=('robust','smoothed','normalized','natural')
LAWS=('qumond','nfw','dc14')
RINGS=np.arange(110,166,11)
select=np.searchsorted(A,RINGS)
phi=np.arange(128)*np.pi/64
D=-.5*np.diff(np.eye(6),n=2,axis=0)


def observation(k,tag,rec,stages=False):
    shift=axes(INCLINATION_DEG,20)@np.array(json.loads(Path('geometry.json').read_text())['p3_to_iorio_EN_arcsec'])
    if k==0:
        shift*=0
    image,center=tracer(tag,folder)
    f=map_coordinates(image,offsets+np.array(center)[:,None,None],order=1)
    W,r,t=transfer(cov(rec))
    x,y=r*np.cos(t)-shift[0],r*np.sin(t)-shift[1]
    r,t=np.hypot(x,y),np.arctan2(y,x)
    keep=(r>=A[0])&(r<=A[-1])
    weight=W@keep.astype(float)
    assert weight.min()>.99
    W=W[:,keep].multiply((1/weight)[:,None]).tocsr()
    t=t[keep]
    coords=np.stack((r[keep]-A[0],1+np.mod(t,2*np.pi)*128/(2*np.pi)))
    if stages:
        from ddo133_rotline import basis,theta
        uniform=np.linalg.pinv(basis)
        weighted=np.linalg.pinv(f[...,None]*basis)*f[:,None,:]
        np.testing.assert_allclose(weighted@basis,np.broadcast_to(np.eye(7),(6,7,7)),atol=1e-10)
        def pencil(offset):
            grid=RINGS[None,:,None]*np.stack([np.cos(theta),np.sin(theta)])[:,None,:]
            x,y=grid-offset[:,None,None]
            assert x.shape==y.shape==(6,256)
            restored=x+offset[0]+1j*(y+offset[1])
            np.testing.assert_allclose(restored,RINGS[:,None]*np.exp(1j*theta),atol=1e-11,rtol=0)
            assert np.hypot(x,y).min()>=A[0] and np.hypot(x,y).max()<=A[-1]
            a=np.arctan2(y,x)
            return np.stack([np.hypot(x,y)-A[0],1+np.mod(a,2*np.pi)*128/(2*np.pi)]),a
        rays=[pencil(shift*0),pencil(shift)]
    def project(uv,save_signal=None):
        u,v=[map_coordinates(np.pad(a,((0,0),(1,1)),mode='wrap'),coords,order=1,cval=np.nan) for a in uv]
        speed=np.sin(inc)*(u*np.sin(t)+v*np.cos(t))
        signal=mix_spectra(speed,W,f)
        fitted=fit(signal[None],f,start)[0]
        if save_signal is not None:
            save_signal(signal,f,fitted)
        if not stages:
            return fitted
        result={tag:fitted}
        for name,(pos,a) in zip(('sample','offset'),rays,strict=True):
            u,v=[map_coordinates(np.pad(b,((0,0),(1,1)),mode='wrap'),pos,order=1,cval=np.nan) for b in uv]
            result[name]=(np.sin(inc)*(u*np.sin(a)+v*np.cos(a)))@uniform.T
        mean=(W@speed).reshape(f.shape)
        result[tag+'_mean']=mean@uniform.T
        result[tag+'_weighted']=(weighted@mean[...,None])[...,0]
        return result
    return project


def run(job,observe=None):
    base,k,origin,gas,profile,stellar,steps,*opts=job
    stages=bool(opts and opts[0])
    path=base/f'ddo133_mass_1753409_{5 if k==0 else 7}/products/planes.npz'
    prefix=f'extended_{gas}_fine_'
    if gas in ('smoothed','normalized'):
        path=base/f'ddo133_beamforce_1757387/products/{origin}_{gas}.npz'
        prefix=''
    with np.load(path) as z:
        Q,N=[modes(z[prefix+m+'_plane']) for m in ('q','g')]
    labels,h=grid(stellar,.3,'assigned')
    beams={tag:observation(k,tag,rec,stages) for tag,rec in zip(('NA','R'),meta['files'],strict=True)}
    fitdata=smooth(*profile,11.)
    out={}; audit=[]
    for law in LAWS:
        mono,F=Q if law=='qumond' else N
        halo=h[labels.index((law,0.,0.)),DI]
        key=dict(origin=origin,gas=gas,law=law)
        vc2=(mono*A*KPC+halo)[select]
        out[law,'cold']=np.sqrt(vc2)
        out[law,'pressure']=np.sqrt(vc2-64*fitdata(RINGS[:,None])[1].ravel())
        tracks={name:[] for name in ('intrinsic','NA','R')}
        for uv,s in evolve(A,128,mono,F,halo,fitdata,1.,12,True,min_steps=steps,
                           projector=lambda u,v:np.stack([u,v])):
            assert s['depth']==0 and np.isfinite(uv).all()
            audit.append(dict(**key,**s))
            u,v=uv[:,select]
            los=np.sin(inc)*(u*np.sin(phi)+v*np.cos(phi))
            co=[los.mean(1)]+[2*(los*fn(j*phi)).mean(1) for j in (1,3,5) for fn in (np.cos,np.sin)]
            tracks['intrinsic'].append(np.stack(co,axis=1))
            for tag,project in beams.items():
                if not stages:
                    callback=None if observe is None else observe(law,tag,s['myr'])
                    tracks[tag].append(project(uv,callback))
                    continue
                for name,values in project(uv).items():
                    if name in ('sample','offset') and tag=='R':
                        np.testing.assert_allclose(values,tracks[name][-1],atol=1e-11)
                    else:
                        tracks.setdefault(name,[]).append(values)
        for tag,arr in tracks.items():
            z=np.stack(arr)
            assert z.shape==(12,6,7) and np.isfinite(z).all() and z[:,:,1].min()>0
            if steps==72 and gas=='robust' and law=='qumond' and tag!='intrinsic':
                with np.load(base/'ddo133_quadnoise_1754679/products/mock.npz') as ref:
                    np.testing.assert_allclose(z,ref[f'{tag}_{k}_ref'][0],atol=1e-8,rtol=0)
            out[law,tag]=z
        print(key,flush=True)
    return (origin,gas),out,audit


def main(base,out,steps):
    jobs,_=prepare(base,folder)
    cases=[]
    for k,origin in [(0,'p3'),(9,'iorio')]:
        q=next(z for z in jobs if z[0]==k and z[4][0]=='qumond')
        with np.load(base/f'ddo133_mass_1753409_{5 if k==0 else 7}/products/planes.npz') as z:
            stellar=float(z['extended_mass'])
        cases.extend((base,k,origin,gas,q[2],stellar,steps) for gas in MAPS)
    out.mkdir()
    with get_context('spawn').Pool(4) as pool:
        result=pool.map(run,cases)
    write_csv(out/'audit.csv',[row for _,_,rows in result for row in rows])
    data={key:d for key,d,_ in result}
    np.savez_compressed(out/'tracks.npz',**{'_'.join((*key,*idx)):v for key,d in data.items() for idx,v in d.items()})
    old=read(base/'ddo133_beamgap_1757396/products/bends.csv')
    bends=[]
    for (origin,gas),d in data.items():
        for law in LAWS[1:]:
            ref=[float(a['real']) for a in old if (a['origin'],a['map'],a['metric'])==(origin,gas,law)]
            for tag in ('cold','pressure','intrinsic','NA','R'):
                q,h=[d[x,tag] for x in ('qumond',law)]
                z=2*np.log10(q[None]/h[None] if q.ndim==1 else q[:,:,1]/h[:,:,1])
                values=z@D.T
                if tag=='cold':
                    np.testing.assert_allclose(values[0],ref,atol=1.e-12,rtol=0)
                for j,v in enumerate(values):
                    bends.append(dict(origin=origin,gas=gas,law=law,projection=tag,
                                      myr=0 if len(values)==1 else 10*(j+1),
                                      **{f'r{a}':val for a,val in zip(RINGS[1:-1],v,strict=True)}))
    assert len(bends)==608
    write_csv(out/'bends.csv',bends)


if __name__=='__main__':
    main(Path(sys.argv[2]),Path(sys.argv[3]),int(sys.argv[4]))
