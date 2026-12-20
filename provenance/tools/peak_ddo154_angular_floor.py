"""A conservative bound when the primary force can also vary with azimuth."""
import json
from pathlib import Path
import sys
import numpy as np
from peak_ddo154_rings import r, sample_planes
from peak_ddo154_companion import D, geometry, moment, residual


def projected(g, theta, norm, order):
    # n is perpendicular to every central force at the assumed companion.
    # For the primary n.e_R = sin(theta), n.e_phi = cos(theta)-R/D.
    # Thus harmonics through order m give a polynomial through m+1 in n.g.
    u = np.stack([np.cos(theta),np.sin(theta)],axis=-1)
    q = r[:,None,None]/D
    n = np.stack([q[...,0]*u[:,1], 1-q[...,0]*u[:,0]],axis=2)
    poly = np.column_stack([np.ones(len(theta))]+[f(k*theta) for k in range(1,order+2)
                                                  for f in (np.cos,np.sin)])
    a = np.linalg.norm(n,axis=-1)
    z = np.sum(n*g,axis=2)/norm[:,None]
    answer = []
    for y, length in zip(z,a,strict=True):
        design = poly/length[:,None]
        target = y/length
        fit, _, rank, _ = np.linalg.lstsq(design,target,rcond=None)
        assert rank == design.shape[1]
        answer.append(target - design@fit)
    return np.array(answer)


def rms(a):
    return float(np.sqrt(np.mean(a*a)))


def test():
    theta = np.arange(512)*2*np.pi/512
    u, xy, _ = geometry(theta)
    v = u[:,::-1]*[-1,1]
    ds = xy-[D,0.]
    f = ds*(.002+np.exp(-np.linalg.norm(ds,axis=-1)/16))[...,None]
    f += xy @ np.array([[.9,.3],[.3,-.7]]) + [.01,.02]
    f += (3+.1*r[:,None,None])*u
    f += (1+r[:,None,None]**.5)*v*np.cos(2*theta)[:,None]
    f += (1+r[:,None,None]**2)*u*np.sin(2*theta)[:,None]
    norm = np.ones_like(r)
    zero = rms(projected(f,theta,norm,2))
    assert zero < 1e-12
    # The added force has fourth angular order in polar components.
    extra = .08*u*np.cos(4*theta)[:,None]
    perturbed = f + extra
    signal = rms(projected(perturbed,theta,norm,2))
    assert .001 < signal < .08
    assert rms(projected(perturbed,theta,norm,4))<1.e-12
    np.testing.assert_allclose(projected(perturbed,theta,norm,2),
                               projected(extra[None,:,:],theta,norm,2),atol=1e-12,rtol=0)
    return dict(control=zero,injected=signal)


def analyze(path):
    planes, t, u, length, time, *_ = sample_planes(path)
    scale = length/time**2/100
    norm = np.mean(np.sum(planes["disc"][:,:,1]*u,axis=-1),axis=1)*scale
    assert np.all(norm>0)
    _,_,w=geometry(t)
    result = {}
    for j,key in enumerate(("newton","qumond")):
        fields = {name:f[:,:,j]*scale for name,f in planes.items()
                  if name in ("disc","one","disc_one","uniform")}
        fields["interaction"] = fields["disc_one"]-fields["disc"]-fields["one"]
        for name,g in fields.items():
            rec = {}
            for order in (0,1,2,4):
                rem = projected(g,t,norm,order)
                half = projected(g[:,::2],t[::2],norm,order)
                rec[str(order)] = dict(bound=rms(rem),half_bound=rms(half),
                      rings=np.sqrt(np.mean(rem**2,axis=1)).tolist())
            b = [v["bound"] for v in rec.values()]
            assert np.all(np.diff(b)<=1e-13)
            _,_,simple=residual(moment(g,w),norm)
            # The constant-tide family is between the constant-field family and free m=2.
            strict = rms(moment(g,w)/(norm*np.sqrt(2*(1+(r/D)**2))))
            assert b[0]+1e-12 >= strict >= simple-1e-12
            result[key+"_"+name]=rec
            print(path.name,key,name,*b,flush=True)
    return result


if __name__=="__main__":
    checks = test()
    data = {path.name.split("_")[-1]:analyze(path) for path in map(Path,sys.argv[1:])}
    assert len(data) in (4,5)
    Path("angular.json").write_text(json.dumps(dict(control=checks, radii_kpc=r.tolist(),runs=data),
                                               allow_nan=False,indent=2)+"\n")
