"""Forward-project the existing gas histories at actual H I pixel centres."""
import sys,json
from pathlib import Path
from multiprocessing import get_context
import numpy as np
from scipy.spatial import cKDTree
from g480_gas import unit,R,task,beam_weights,save,covariance

def positions(base,beam):
    with np.load(base/'ngc1744_disc_1751472/measured/r10_t00.npz') as z:
        p = np.column_stack((z['major_arcsec'],z['minor_arcsec']))
        mass = z['signed_hi_msun']
    info, = [v for v in json.loads(beam.read_text())['maps'] if v['configuration']=='r10_t00']
    assert len(p)==info['pixels_in_source_mask']
    sky = np.array([1.,np.cos(np.deg2rad(62))])
    targets = R[:,None,None]*unit
    dist,idx = cKDTree(p*sky).query(targets*sky)
    limit = np.sqrt(info['pixel_area_arcsec2']/2)
    valid = (dist<=limit+1.e-5)&(mass[idx]>0)
    return p[idx],idx,mass[idx],dist,valid,covariance(info)

class Capture:
    def __init__(self,p):
        self.p = p
        self.records = {}
    def prepare(self,pos,a,n,cov):
        self.B,ok = beam_weights(pos.reshape(-1,2),np.repeat(a,n),self.p,cov)
        assert ok.all()
    def record(self,law,high,d,los):
        flux = self.B@d.ravel()
        assert flux.min()>0
        speed = (self.B@(d*los).ravel())/flux
        self.records.setdefault((law,high),[]).append(np.stack([speed,flux]).reshape(2,6,64))

def worker(job):
    capture = Capture(positions(*job[:2])[0])
    checks,rows = task(job,capture)
    values = np.array([[capture.records[l,k] for k in (0,1)] for l in 'qh'])
    assert values.shape==(2,2,6,2,6,64) and np.isfinite(values).all()
    return checks,rows,values

def main(base,beam,prior):
    p,idx,mass,dist,valid,cov = positions(base,beam)
    print('positive and within half pixel diagonal',valid.sum(1),flush=True)
    print('complete opposing directions',[(valid[i,:32]&valid[i,32:]).all(0).sum() for i in ([0,2,4],[1,3,5])],flush=True)
    jobs = [(base,beam,c,d,w) for c in 'AC' for d in (2,1) for w in (0,10,20)]
    with get_context('spawn').Pool(4) as pool:
        results = pool.map(worker,jobs,chunksize=1)
    for j,name in enumerate(('checks.csv','responses.csv')):
        save(Path(name),[v for item in results for v in item[j]])
        assert Path(name).read_bytes()==(prior/name).read_bytes()
    np.savez_compressed('models.npz',p=p,idx=idx,mass=mass,dist=dist,valid=valid,cov=cov,
                        values=np.stack([v[2] for v in results]).reshape(2,2,3,2,2,6,2,6,64))
    print('exact replay of 48 histories')

if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
