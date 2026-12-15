"""Compare synchronized post-kick velocities with the coarse force integral."""
from pathlib import Path
import sys
import numpy as np
from g480_series import ROOT, write
from g480_impulse import times, read, clock, split, check, norm
from g480_sync import check as verify


def trajectory(root,level):
    a,f = read(root,13,level)
    v = []
    for j,epoch in enumerate(a,1):
        k = np.fromfile(root/f'kicks_{j:04d}.bin',dtype='<f8')
        r = np.fromfile(root/f'forces_{j:04d}.bin',dtype='<f8')
        assert k[0]==epoch
        count = 8**(level-10)
        post,kick = np.split(k[1:].reshape(2930,64,6)/count,2,axis=2)
        verify(r[1:].reshape(2930,64,10)[:,:,7:]/count,post,kick)
        v.append(post)
    return a,times(root,13),f,v


def score(t,g,h,x,y):
    def integrate(z):
        w = np.diff(t).reshape((-1,)+(1,)*(z.ndim-1))
        return np.cumsum(w*(z[:-1]+z[1:])/2,axis=0)
    q,r = integrate(g),integrate(h)
    for j in range(1,len(t)):
        dx,dy = x[j]-x[0],y[j]-y[0]
        d = dy-dx
        pred = r[j-1]-q[j-1]
        np.testing.assert_allclose(y[j]-x[j],y[0]-x[0]+d,rtol=1e-12,
                                   atol=1e-14*max(norm(x[j]),norm(y[j])))
        assert norm(dx)>0 and norm(d)>0 and norm(pred)>0
        yield dict(step=j,velocity_gap=norm(y[j]-x[j])/norm(x[j]),
                   initial_gap=norm(y[0]-x[0])/norm(x[0]),
                   increment_gap=norm(d)/norm(dx),estimated_gap=norm(pred)/norm(dx),
                   prediction_error=norm(pred-d)/norm(d),
                   alignment=np.sum(pred*d)/(norm(pred)*norm(d)),
                   error11=norm(dx-q[j-1])/norm(dx),error12=norm(dy-r[j-1])/norm(dy))


def test():
    check()
    t = np.array([0.,1.,3.])
    g = (1+t[:,None])*np.array([1.,2.])
    x = 1+(t+t*t/2)[:,None]*np.array([1.,2.])
    for row in score(t,g,2*g,x,2*x+5):
        np.testing.assert_allclose([row[k] for k in ('increment_gap','estimated_gap','prediction_error',
                                                     'alignment','error11','error12')],[1,1,0,1,0,0])
    np.testing.assert_allclose([r['prediction_error'] for r in score(t,g,0*g,x,2*x+5)],2)


def main(low,high):
    a,t,g,x = trajectory(low,11)
    b,s,h,y = trajectory(high,12)
    assert clock(a,b).all()
    np.testing.assert_array_equal(t,s)
    with np.load(ROOT/'g480_members_1758840/labels.npz') as f:
        regions = dict(virial_all=f['virial_votes']==5,inner_any=f['inner_votes']>0)
    rows = []
    for region,take in regions.items():
        for mode in ('vector','shear'):
            def project(z):
                u = z[take]
                return u-u.mean((0,1)) if mode=='vector' else split(u)['shear']
            arrays = [np.stack(list(map(project,seq))) for seq in (g,h,x,y)]
            for row in score(t,*arrays):
                rows.append(dict(region=region,mode=mode,a=a[row['step']],**row))
    assert len(rows)==48
    write(Path('motion.csv'),rows)


if __name__=='__main__':
    test()
    if sys.argv[1:]!=['--test']:
        main(*map(Path,sys.argv[1:]))
