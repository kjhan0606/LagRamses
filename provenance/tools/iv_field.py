"""Fixed baryons at z=0. Compare an imposed field to gas streaming in FIRE-2."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

from native import A0, SI, assign, field_at, frame, poisson, unit, write
from environment import source, regression
from g451_contrast import difference

RADII = np.arange(7.25,14.,.5)
IN, OUT = RADII[:6], RADII[6:]
NAMES = "m11b m11c m11d m11e m11h m11i m11q m11v".split()


def verify():
    regression()
    # Multiplicative offsets cancel. A factor two only at large R changes D by log10(2).
    g = 1.e-10/RADII
    f = g/(-np.expm1(-np.sqrt(g/1.2e-10)))
    control = 3*f
    control[6:] *= 2.
    result = difference(RADII,IN,OUT,g,control)
    np.testing.assert_allclose(result["D_dex"],np.log10(2.),atol=1.e-13,rtol=0)
    assert result["lower_outer_gbar"]
    control[-1] = np.nan
    assert difference(RADII,IN,OUT,g,control)["D_dex"] is None
    control[-1] = -1.
    assert difference(RADII,IN,OUT,g,control)["invalid_kpc"]==[13.75]


def velocities(gas, axis):
    z = gas[:,:3]@axis
    radial = gas[:,:3]-z[:,None]*axis
    r = np.linalg.norm(radial,axis=1)
    v = np.einsum("ij,ij->i",np.cross(axis,radial),gas[:,4:7])/np.maximum(r,1.e-12)
    weight = gas[:,3]*gas[:,7]
    result = []
    for c in RADII:
        sel = (r>=c-.25)&(r<c+.25)&(abs(z)<1)&(weight>0)
        w = weight[sel]
        eff = w.sum()**2/(w@w) if len(w) else 0.
        speed = np.average(v[sel],weights=w) if len(w) else 0.
        result.append((eff,speed,SI*speed**2/c if eff>=100 and speed>0 else np.nan))
    return np.array(result).T


def run(host,n,length):
    with np.load(host+".npz",allow_pickle=False) as parts:
        gas,stars,dm = (parts[k] for k in ("gas","star","dm"))
    with open("curves.csv") as f:
        anchor = [a for a in csv.DictReader(f) if a["host"]==host and
                  int(a["n"])==n and float(a["r"]) in RADII and int(a["cut"])==20]
    np.testing.assert_array_equal(RADII,[float(a["r"]) for a in anchor])
    def verify_field(name,values):
        np.testing.assert_allclose(values,[float(a[name]) for a in anchor],
                                   rtol=1.e-8,atol=0,equal_nan=True)
    z = frame(gas,10.)
    x = unit(np.cross(z,np.eye(3)[np.argmin(abs(z))]))
    y = np.cross(z,x)
    eff,vphi,grot = velocities(gas,z)
    verify_field("neff",eff)
    verify_field("gas",grot)
    t = np.arange(256)*2*np.pi/256
    rays = np.cos(t[:,None])*x+np.sin(t[:,None])*y
    points = np.vstack([np.zeros((1,3)),(RADII[:,None,None]*rays).reshape(-1,3)])
    dx = length/n

    def relative(phi):
        f = field_at(phi,dx,points)
        return (f[1:]-f[0]).reshape(len(RADII),len(rays),3)

    def project(f):
        inward = -np.sum(f*rays,axis=-1)*SI
        assert np.isfinite(inward).all()
        return dict(mean=inward.mean(1),median=np.median(inward,axis=1))

    phi = poisson(assign([gas[:,:4],stars[:,:4]],n,dx),dx,.25)
    bar = project(relative(phi))
    total = relative(phi)+relative(poisson(assign([dm[:,:4]],n,dx),dx,.25))
    halo = project(total)
    verify_field("bar",bar["mean"])
    verify_field("native",halo["mean"])
    metrics, curves = [], []
    cases = [("zero",0,0.,np.zeros(3))]
    for label,axis in zip(("x","y","z"),(x,y,z)):
        for sign in (1,-1):
            for e in (.003,.03):
                cases.append((label,sign,e,sign*e*A0*axis))
    values = {}
    for label,sign,e,ext in cases:
        # Re-solve the phantom density at fixed baryons. Do not add a velocity boost.
        q = project(relative(phi)+relative(poisson(source(phi,dx,ext),dx)))
        if not e:
            verify_field("Q",q["mean"])
        np.testing.assert_allclose((total+ext)-ext,total,rtol=0,atol=1.e-10)
        for statistic in ("mean","median"):
            a = bar[statistic]
            tag = dict(host=host,n=n,box_kpc=length,statistic=statistic,axis=label,sign=sign,e=e)
            fields = dict(halo=halo[statistic],stream=grot,q=q[statistic])
            ds = {key:difference(RADII,IN,OUT,a,v) for key,v in fields.items()}
            values[statistic,label,sign,e] = ds["q"]["D_dex"]
            metrics.append(dict(**tag,**ds))
            for i,r in enumerate(RADII):
                curves.append(dict(**tag,r_kpc=r,bar=a[i],halo=fields["halo"][i],q=fields["q"][i],
                                   vphi_kms=vphi[i],neff=eff[i],stream=grot[i]))
        print(host,n,label,sign,e,flush=True)
    result = {}
    for statistic in ("mean","median"):
        base = next(v for v in metrics if v["statistic"]==statistic and v["axis"]=="zero")
        shifts = {}
        for name in "xyz":
            for sign in (1,-1):
                a,b = (values[statistic,name,sign,e] for e in (.003,.03))
                shifts[name+str(sign)] = None if a is None or b is None else b-a
        delta = list(shifts.values())
        g,h = [base[c]["D_dex"] for c in ("stream","halo")]
        result[statistic] = dict(field_shifts=shifts,
            mean_shift=None if None in delta else float(np.mean(delta)),
            stream_minus_halo=None if None in (g,h) else g-h,
            invalid_stream_kpc=base["stream"]["invalid_kpc"],
            lower_outer_gbar=base["halo"].get("lower_outer_gbar"))
    return result,metrics,curves


if __name__=="__main__":
    verify()
    n = int(sys.argv[1])
    length = {256:64.,384:96.,512:64.}[n]
    targets = sys.argv[2:]
    assert targets and set(targets)<=set(NAMES) and len(set(targets))==len(targets)
    summary, metrics, curves = {}, [], []
    for host in targets:
        summary[host], group, rows = run(host,n,length)
        metrics.extend(group)
        curves.extend(rows)
    write("rings",curves)
    for name,obj in (("summary",summary),("contrasts",metrics)):
        Path(name+".json").write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
