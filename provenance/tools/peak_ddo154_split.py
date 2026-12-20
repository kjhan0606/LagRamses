"""Split a companion between opposite sides at fixed total mass and host."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from peak_ddo154_rings import KPC, r, sample_planes

MSUN = 1.98847e30
G = 6.6743e-11
radius_m = r*KPC/100


def even(field):
    # In polar components the half-turn has no additional sign.
    assert field.shape[1] % 2 == 0
    return .5*(field+np.roll(field,field.shape[1]//2,axis=1))


def polar(g, theta):
    co, si = np.cos(theta), np.sin(theta)
    x, y = g[...,0], g[...,1]
    return np.stack((x*co+y*si,y*co-x*si),axis=-1)


def norm(field):
    return np.sqrt(np.mean(np.sum(field**2,axis=-1),axis=1))


def shells(extra):
    mass = radius_m**2 * extra/(G*MSUN)
    dm = np.diff(mass,prepend=0.)
    rho = dm / ((4*np.pi/3)*np.diff(r**3,prepend=0.))
    # Independent reconstruction for the piecewise constant shell model.
    recovered = G*MSUN*np.cumsum(rho*(4*np.pi/3)*np.diff(r**3,prepend=0.))/radius_m**2
    np.testing.assert_allclose(recovered,extra,rtol=1.e-13,atol=1.e-25)
    return dict(mass_msun=mass,shell_msun_kpc3=rho,
                min_shell_mass_msun=dm.min(),nonnegative=bool(np.all(dm>=0)),
                declining=bool(np.all(dm>=0) and np.all(np.diff(rho)<=0)))


def control():
    t = np.arange(512)*2*np.pi/512
    xy = r[:,None,None]*np.stack([np.cos(t),np.sin(t)],axis=-1)
    # Shared non-axisymmetric host, an asymmetric source and its half-turn.
    host = xy @ np.array([[.2,.6],[.6,.3]])+np.sin(xy)
    def perturber(v):
        z=v-[31.,2.]
        return z/(1+np.sum(z*z,axis=-1,keepdims=True))**1.5
    a = polar(host+perturber(xy)+[1.,5.],t)
    b = polar(host+.5*(perturber(xy)-perturber(-xy))+[-.1,.4],t)
    err = max(norm(even(b-a)))
    assert err<1e-13
    injected = np.stack([.4+.6*np.cos(2*t),.3*np.sin(2*t)],axis=-1)
    fit = even(b+injected-a)
    np.testing.assert_allclose(norm(fit), np.sqrt(.4**2+(.6**2+.3**2)/2),atol=1e-13,rtol=0)
    assert shells(1.e-11/r)["declining"]
    assert not shells(1.e-11/r**3)["nonnegative"]
    assert not shells(1.e-11*r**2)["declining"]
    return dict(half_turn_error=err,known_quadrupole=True,shell_controls=True)


def analyze(path):
    planes, t, _, length, time, _, tests, dx, box, edge, _ = sample_planes(path)
    np.testing.assert_allclose(tests[1,-1],tests[2,-1],rtol=1e-9,atol=0)
    np.testing.assert_allclose(tests[4,-1],tests[5,-1],rtol=1e-9,atol=0)
    fields = [{name:polar(v[:,:,idx,:]*length/time**2/100,t) for name,v in planes.items()}
              for idx in (0,1)]
    gn,gq = fields
    def mean(f):
        return np.mean(f[:,:,0],axis=1)
    base = mean(gq["disc"])
    assert np.all(base>0)
    out = dict(dx_pc=dx*box*1000,box_kpc=box,edge_parameter_kpc=edge,disc_mean_ms2=base)
    for g,model in zip(fields,("newton","qumond")):
        x,y = g["disc_one"],g["disc_pair"]
        diff = even(y-x)
        # Re-evaluate at half the angular sampling and compare the projected vector.
        half = even(y[:,::2]-x[:,::2])
        a,b = mean(x),mean(y)
        np.testing.assert_allclose(mean(diff),b-a,atol=1e-24,rtol=0)
        assert np.all(a>0) and np.all(b>0)
        delta = np.log10(b/a)
        amp = norm(diff)/base
        radial = mean(diff)/base
        c2 = 2*np.mean(diff[:,:,0]*np.cos(2*t),axis=1)/base
        s2 = 2*np.mean(diff[:,:,1]*np.sin(2*t),axis=1)/base
        assert np.all(radial**2+.5*(c2*c2+s2*s2) <= amp**2 + 1e-20 + 1e-12*amp**2)
        out[model] = dict(log10_ratio=delta,delta_kms=(np.sqrt(b*radius_m)-np.sqrt(a*radius_m))/1000,
            mean_fraction=radial,cos2_radial=c2,sin2_azimuthal=s2,even_rms_fraction=amp,
            lower_bound=.5*np.sqrt(np.mean(amp**2)),mean_only_bound=.5*np.sqrt(np.mean(radial**2)),
            mean_power_fraction=np.sum(radial**2)/np.sum(amp**2),
            second_power_fraction=.5*np.sum(c2**2+s2**2)/np.sum(amp**2),
            half_sampling_rms_change=np.max(abs(norm(half)/base-amp)),
            half_sampling_mean_change=np.max(abs(mean(half)/base-radial)))
    assert np.max(out["newton"]["even_rms_fraction"]) < 1e-5
    for key in ("disc_one","disc_pair"):
        out[key] = shells(mean(gq[key])-mean(gn[key]))
    # Keep the mean baryonic acceleration of the target fixed in both RAR points.
    out["gbar_ms2"] = mean(gn["disc"])
    assert np.all(out["gbar_ms2"]>0)
    return out


if __name__ == "__main__":
    checks = control()
    cases = {p.name.split("_")[-1]:analyze(p) for p in map(Path,sys.argv[1:])}
    assert len(cases) in (4,5)
    result = dict(radii_kpc=r,control=checks,cases=cases,spacing=[])
    for left,right in (("1792330","1792331"),("1792331","1792490"),("1792330","1792364"),("1792330","1792365")):
        if right not in cases:
            continue
        a,b = [cases[k]["qumond"] for k in (left,right)]
        changes = {k:np.max(abs(a[k]-b[k])) for k in
                   ("delta_kms","log10_ratio","cos2_radial","sin2_azimuthal","lower_bound")}
        result["spacing"].append(dict(left=left,right=right,changes=changes))
    for job, data in cases.items():
        q = data["qumond"]
        print(job, data["dx_pc"],"mean_dex",q["log10_ratio"][-1],"dv",q["delta_kms"][-1],
              "bound",q["lower_bound"],"mean_power",q["mean_power_fraction"],"m2_power",q["second_power_fraction"],
              "declining",data["disc_one"]["declining"],data["disc_pair"]["declining"])
    with open("contrast.csv","x",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        keys = ("delta_kms","log10_ratio","cos2_radial","sin2_azimuthal","even_rms_fraction")
        writer.writerow(["job","r_kpc","gbar_ms2",*keys,"one_mass_msun","pair_mass_msun"])
        for job,d in cases.items():
            for i,x in enumerate(r):
                writer.writerow([job,x,d["gbar_ms2"][i],*[d["qumond"][k][i] for k in keys],
                                 d["disc_one"]["mass_msun"][i],d["disc_pair"]["mass_msun"][i]])
    Path("summary.json").write_text(json.dumps(result,default=lambda x:x.tolist(),indent=2,allow_nan=False)+"\n")
