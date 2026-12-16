"""Compare raw Group 480 two-fluid starts at identical Lagrangian sites."""
import json
from pathlib import Path
import sys
import numpy as np
from lcdm_g434_trace_density import grid


def metrics(x):
    assert np.isfinite(x).all()
    return dict(min=float(x.min()),p01=float(np.quantile(x,.01)),p99=float(np.quantile(x,.99)),
                max=float(x.max()),rms=float(np.sqrt(np.mean(x*x))))


def compare(x,y):
    assert x.shape==y.shape
    # Fit y = a*x without subtracting the mean. Retain the residual explicitly.
    xx,xy,yy = np.sum(x*x),np.sum(x*y),np.sum(y*y)
    assert xx>0 and yy>0
    a = xy/xx
    return dict(gain_99_over_49=float(a),cosine=float(xy/np.sqrt(xx*yy)),
                relative_residual=float(np.sqrt(np.sum((y-a*x)**2)/yy)))


def sample(root,z):
    info = json.loads((root/'audit.json').read_text())
    assert info['redshift']==z and info['levels'][-1]['level']==11
    cells = (np.floor(np.loadtxt(root/'points.txt')*256).astype(int)+info['shift_xyz'])%256
    assert len(np.unique(cells,axis=0))==len(cells)==2930
    folder = root/'ics/level_011'
    mask,o = grid(folder/'ic_refmap',z,11)
    xyz = (cells[:,None,:]*8+np.indices((8,8,8)).reshape(3,-1).T-o).reshape(-1,3)
    assert len(xyz)==1500160
    def index(offset):
        p = xyz+offset
        assert (p>=0).all() and (p<mask.shape[::-1]).all()
        return tuple(p.T[::-1])
    centre = index(0)
    assert (mask[centre]==1).all()
    def field(name):
        a,b = grid(folder/('ic_'+name),z,11)
        np.testing.assert_array_equal(o,b)
        assert a.shape==mask.shape
        return a
    def vector(name):
        return np.stack([field(name+k)[centre] for k in 'xyz'],axis=1).astype(float)
    d = field('deltab')[centre].astype(float)
    assert (d<=-1).sum()==info['levels'][-1]['trace']['nonpositive']
    vb,vc = vector('velb'),vector('velc')
    disp = [field('posc'+k) for k in 'xyz']
    results = dict(delta_b=d,gas=vb,cdm=vc,stream=vb-vc,
                   displacement_cells=vector('posc')*(2048/25))
    report = dict(trace=len(d),nonpositive=int((d<=-1).sum()),below_floor=int((d<-.9).sum()),
                  added_fraction=float(np.maximum(-.9-d,0).sum()/(1+d).sum()))
    for step in (1,2):
        grad = np.empty((len(d),3,3))
        supported = np.ones(len(d),bool)
        for j,offset in enumerate(step*np.eye(3,dtype=int)):
            left,right = index(-offset),index(offset)
            supported &= (mask[left]==1)&(mask[right]==1)
            for i,a in enumerate(disp):
                grad[:,i,j] = (a[right].astype(float)-a[left])*(2048/(50*step))
        assert supported.any()
        grad = grad[supported]
        jac = np.linalg.det(np.eye(3)+grad)
        iso = np.trace(grad,axis1=1,axis2=2)/3
        shear = (grad+grad.transpose(0,2,1))*.5-iso[:,None,None]*np.eye(3)
        report[str(step)] = dict(supported=int(supported.sum()),jacobian=metrics(jac),
                                 nonpositive_jacobian=int((jac<=0).sum()),
                                 shear_norm=metrics(np.linalg.norm(shear,axis=(1,2))))
        results[f'gradient_{step}'] = grad
        results[f'shear_{step}'] = shear
        results[f'support_{step}'] = supported
    report['fields'] = {k:metrics(v) for k,v in results.items() if v.dtype!=bool}
    return xyz+o,results,report


if __name__=='__main__':
    a,b = map(Path,sys.argv[1:])
    for name in ('points.txt','noise.sha256'):
        assert (a/name).read_bytes()==(b/name).read_bytes()
    u,x,r = sample(a,49)
    v,y,s = sample(b,99)
    np.testing.assert_array_equal(u,v)
    for i in (1,2):
        np.testing.assert_array_equal(x[f'support_{i}'],y[f'support_{i}'])
    pairs = {k:compare(t,y[k]) for k,t in x.items() if t.dtype!=bool}
    Path('epoch.json').write_text(json.dumps(dict(z49=r,z99=s,pairs=pairs),indent=2,allow_nan=False)+'\n')
