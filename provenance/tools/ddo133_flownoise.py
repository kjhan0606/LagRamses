"""Inject off-source channel noise before the fixed nonlinear spectral estimator."""
from multiprocessing import get_context
from ddo133_beamflow import run,prepare,folder,Path,sys,np,write_csv,MAPS,LAWS,meta,fit,start
from ddo133_rotline import noise

AGES=(30,60,90)


def inject(job):
    base,k,origin,gas=job[:4]
    trials={}
    patches={tag:list(noise(folder/'noise_cubes'/rec['file']))
             for tag,rec in zip(('NA','R'),meta['files'],strict=True)}
    def observer(law,tag,age):
        if age not in AGES:
            return None
        def record(signal,f,clean):
            key=f'{origin}_{gas}_{law}_{tag}_{age}'
            assert key not in trials
            values=np.concatenate([fit(signal+block,f,start)
                                   for patch in patches[tag] for block in np.split(patch,6)])
            assert values.shape==(144,6,7) and np.isfinite(values).all() and values[...,1].min()>0
            if age==60 and law=='qumond' and gas=='robust':
                # Compare the first noise placement to a separate single-spectrum run.
                check=fit((signal+patches[tag][0][0])[None],f,start)[0]
                np.testing.assert_allclose(check,values[0],atol=1.e-6,rtol=0)
            trials[key]=values
        return record
    _,clean,audit=run(job,observe=observer)
    with np.load(base/'ddo133_beamflow_1757419/products/tracks.npz') as ref:
        for (law,tag),a in clean.items():
            np.testing.assert_allclose(a,ref[f'{origin}_{gas}_{law}_{tag}'],atol=1e-10,rtol=0)
    assert len(trials)==18
    return trials,audit


def main(base,out):
    jobs,_=prepare(base,folder)
    cases=[]
    for k,origin in [(0,'p3'),(9,'iorio')]:
        q=next(z for z in jobs if z[0]==k and z[4][0]=='qumond')
        with np.load(base/f'ddo133_mass_1753409_{5 if k==0 else 7}/products/planes.npz') as z:
            stellar=float(z['extended_mass'])
        cases.extend((base,k,origin,gas,q[2],stellar,144) for gas in MAPS)
    out.mkdir()
    with get_context('spawn').Pool(4) as pool:
        result=pool.map(inject,cases)
    write_csv(out/'audit.csv',[row for _,rows in result for row in rows])
    old=base/'ddo133_beamflow_1757419/products'
    assert (old/'audit.csv').read_bytes()==(out/'audit.csv').read_bytes()
    arrays={key:a for block,_ in result for key,a in block.items()}
    assert len(arrays)==144
    np.savez_compressed(out/'noisy.npz',**arrays)


if __name__=='__main__':
    main(Path(sys.argv[2]),Path(sys.argv[3]))
