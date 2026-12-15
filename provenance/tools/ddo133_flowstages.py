"""Decompose the DDO 133 projected bend at fixed physical gas histories."""
from multiprocessing import get_context
from ddo133_beamflow import run,prepare,folder,Path,sys,np,write_csv,MAPS,LAWS,D


def path(tag):
    return ['intrinsic','sample','offset',tag+'_mean',tag+'_weighted',tag]


def rms(y):
    return np.sqrt(np.mean(y*y))


def main(base,out):
    jobs,_=prepare(base,folder)
    cases=[]
    for k,origin in [(0,'p3'),(9,'iorio')]:
        q=next(z for z in jobs if z[0]==k and z[4][0]=='qumond')
        with np.load(base/f'ddo133_mass_1753409_{5 if k==0 else 7}/products/planes.npz') as z:
            stellar=float(z['extended_mass'])
        cases.extend((base,k,origin,gas,q[2],stellar,144,True) for gas in MAPS)
    out.mkdir()
    with get_context('spawn').Pool(4) as pool:
        result=pool.map(run,cases)
    audit=[row for _,_,rows in result for row in rows]
    write_csv(out/'audit.csv',audit)
    old=base/'ddo133_beamflow_1757419/products'
    assert (old/'audit.csv').read_bytes()==(out/'audit.csv').read_bytes()
    data={key:d for key,d,_ in result}
    arrays={'_'.join((*key,*idx)):v for key,d in data.items() for idx,v in d.items()}
    with np.load(old/'tracks.npz') as z:
        assert len(z.files)==120
        for name in z.files:
            np.testing.assert_allclose(arrays[name],z[name],atol=1e-10,rtol=0)
    np.savez_compressed(out/'tracks.npz',**arrays)
    rows=[]; table=[]
    for origin in ('p3','iorio'):
        for law in LAWS[1:]:
            for tag in ('NA','R'):
                seq=path(tag)
                values=[]
                for gas in MAPS:
                    d=data[origin,gas]
                    cold=2*np.log10(d['qumond','cold']/d[law,'cold'])@D.T
                    block=[np.tile(cold,(12,1))]
                    for stage in seq:
                        ratios=d['qumond',stage][:,:,1]/d[law,stage][:,:,1]
                        y=2*np.log10(ratios)@D.T
                        block.append(y)
                        for j,v in enumerate(y):
                            rows.append(dict(origin=origin,law=law,tag=tag,gas=gas,stage=stage,
                                             myr=10*(j+1),r121=v[0],r132=v[1],r143=v[2],r154=v[3]))
                    values.append(block)
                y=np.stack(values).transpose(1,0,2,3).reshape(7,48,4)
                if origin=='p3':
                    np.testing.assert_allclose(y[2],y[3],atol=1e-12)
                peak=np.argmax(abs(y),axis=2)
                ok=peak==peak[0]
                delta=y[-1]-y[1]
                assert rms(delta)>0
                share=[]
                for j,stage in enumerate(seq,1):
                    change=y[j]-y[j-1]
                    fraction=np.sum(change*delta)/np.sum(delta**2) if j>1 else 0.
                    share.append(fraction)
                    table.append(dict(origin=origin,law=law,tag=tag,stage=stage,
                                      rms=rms(y[j]),step_rms=rms(change),share=fraction,
                                      same_sign=np.sum(y[j]*y[0]>0),same_peak=ok[j].sum(),
                                      opposite=np.sum(np.sum(y[j]*y[0],axis=1)<0),
                                      lost=np.sum(ok[j-1]&~ok[j]),gained=np.sum(~ok[j-1]&ok[j])))
                np.testing.assert_allclose(sum(share),1.,atol=1e-10)
                print(origin,law,tag,'peaks',*ok[1:].sum(1),'shares',*np.round(share[1:],3))
    assert len(rows)==2304 and len(table)==48
    write_csv(out/'bends.csv',rows)
    write_csv(out/'summary.csv',table)


if __name__=='__main__':
    main(Path(sys.argv[2]),Path(sys.argv[3]))
