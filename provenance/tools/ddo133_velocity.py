"""Beam response of cold circular speed proxies on the outer DDO 133 rings."""
from pathlib import Path
import sys
import numpy as np

from ddo133_mass import ML, TASKS, CASES, RADII, MESHES, LIGHTS, GASES, DENSE, NATIVE, KPC, radial
from ddo133_weights import ANGLES, BEAMS, OUTER, rays, write_csv
from ddo133_joint import OFFSETS, halo_parameters, dm_v2, dc14_dm_v2, M_PER_KPC

ALL = ("point",)+BEAMS
FACT = M_PER_KPC*1.e-6
RADIAL = DENSE*KPC


def grid(stellar, ml, prescription, offsets=OFFSETS):
    anchor = stellar if prescription=="assigned" else stellar*(.5/ml)
    result = [(("qumond",0.,0.),np.zeros_like(DENSE))]
    for name,fn in (("nfw",dm_v2),("dc14",dc14_dm_v2)):
        for ds,dc in offsets:
            params = halo_parameters(anchor,ds,dc)
            v2 = fn(RADIAL,*params) if name=="nfw" else fn(RADIAL,stellar,*params)[0]
            if not (np.isfinite(v2) & (v2>0)).all():
                raise ValueError("Invalid spherical halo")
            result.append(((name,ds,dc),v2))
    return [k for k,v in result],np.stack([v for k,v in result])


def squared_speeds(q,g,h):
    # Row zero is the independent QUMOND solution. Other rows add only the halo to baryons.
    return np.vstack((q[None,:],g[None,:]+h[1:]))


def interpolate(r, fp, step=1):
    x = DENSE[step-1::step]
    if r.min()<x[0] or r.max()>x[-1]:
        raise ValueError("No extrapolation outside velocity samples")
    return np.stack([np.interp(r,x,v[step-1::step]) for v in fp])

def points():
    xy = rays().reshape(-1,2).T
    n = len(OUTER)
    t = np.zeros((3,n,n*ANGLES))
    for j,s in enumerate([1,2,4]):
        cols = np.arange(0,n*ANGLES,s)
        t[j,cols//ANGLES,cols] = 2.*s/ANGLES*np.cos(cols*2*np.pi/ANGLES)**2
    return xy,t


def operators(folder,n):
    out = dict(point=points())
    for beam in BEAMS:
        with np.load(folder/f"{n}_{beam}.npz") as z:
            out[beam] = z["point"],z["transfer"]
    return out


def projected(t,v2):
    invalid = (v2<=0).any(axis=1)
    if not np.isfinite(v2).all():
        raise ValueError("Nonfinite input")
    values = t@np.sqrt(np.maximum(v2,0.)).T
    values[:,:,invalid] = np.nan
    return values.transpose(0,2,1)

def synthesize(oper, planes, key, pitch, h):
    """Compare 256 / 128 / 64 target angles, two radial grids and the local force."""
    q,g = (planes[key+s+"_mean"] for s in ("q","g"))
    qp,gp = (planes[key+s+"_plane"] for s in ("q","g"))
    curves = [squared_speeds(q[k]*RADIAL*FACT,g[k]*RADIAL*FACT,h) for k in (1,0)]
    result = {}
    for beam,(point,t) in oper.items():
        r = np.hypot(*point)
        v2 = interpolate(r,curves[0])
        mean = projected(t,v2)
        if not np.isfinite(mean).all() or np.min(mean)<=0:
            raise ValueError("No positive mean circular proxy")
        if beam=="point":
            np.testing.assert_allclose(mean[0],np.sqrt(curves[0][:,NATIVE[OUTER]]),rtol=1.e-11)
        sparse = projected(t[:1],interpolate(r,curves[0],2))[0]
        old = projected(t[:1],interpolate(r,curves[1]))[0]
        q2,g2 = (radial(a,point*KPC,pitch)*FACT*r*KPC for a in (qp,gp))
        resolved = squared_speeds(q2,g2,interpolate(r,h))
        local = projected(t,resolved)
        result[beam] = np.stack([*mean,sparse,old,*local])
    return np.stack([result[b] for b in ALL])


TYPES = ("mean","mean128","mean64","step1","azimuth64","local","local128","local64")
ANCHORS = ("assigned","held")


def process(folder, mass_job, weights_job, out, n):
    if not 0<=n<len(CASES):
        raise ValueError("Unknown geometry")
    origin,pa = CASES[n]
    oper = operators(folder/f"ddo133_weights_{weights_job}/products",n)
    out.mkdir()
    table, rows, leaks = {}, [], []
    for beam,(xy,t) in oper.items():
        rad = KPC*np.hypot(*xy)
        for cut in (1.78,1.85):
            part = t[0]@(rad<cut).astype(float)
            total = t[0].sum(axis=-1)
            for k,j in enumerate(OUTER):
                leaks.append(dict(origin=origin,pa=pa,beam=beam,cut_kpc=cut,
                                  ring=RADII[j],flat_response=total[k],inner_response=part[k],
                                  ratio=part[k]/total[k]))
    for im,ml in enumerate(ML):
        task = TASKS.index((ml,n))
        inputs = folder/f"ddo133_mass_{mass_job}_{task}/products/planes.npz"
        with np.load(inputs) as z:
            if (float(z["ml"]),str(z["origin"]),int(z["pa"])) != (ml,origin,pa):
                raise ValueError("Unexpected ordering of fields")
            for light in LIGHTS:
                stellar = float(z[light+"_mass"])
                for anchor in ANCHORS:
                    ids,h = grid(stellar,ml,anchor)
                    for gas in GASES:
                        for mesh,(box,cells) in MESHES.items():
                            key = f"{light}_{gas}_{mesh}_"
                            p = f"{im}_{key}"
                            target = p+anchor
                            if ml==.5 and anchor=="held":
                                table[target] = table[p+"assigned"]
                                continue
                            values = synthesize(oper,z,key,box/cells,h)
                            if values.shape!=(len(ALL),len(TYPES),19,6):
                                raise ValueError("Unexpected data layout")
                            table[target] = values
                            rows.append(dict(origin=origin,pa=pa,ml=ml,gas=gas,light=light,
                                             mesh=mesh,anchor=anchor,stellar_msun=stellar,
                                             n_incomplete_local=int((~np.isfinite(values[:,5]).all(axis=-1)).sum()),
                                             angular_error_kms=np.max(abs(values[:,0]-values[:,1])),
                                             radial_error_kms=np.max(abs(values[:,0]-values[:,3])),
                                             mean_error_kms=np.max(abs(values[:,0]-values[:,4]))))
                print(n,ml,light,flush=True)
    if len(table)!=72 or len(rows)!=60 or len(leaks)!=72:
        raise ValueError("Missing beam projections")
    write_csv(out/"checks.csv",rows)
    write_csv(out/"leakage.csv",leaks)
    write_csv(out/"profiles.csv",[dict(i=i,model=a,stellar=s,concentration=c)
                                   for i,(a,s,c) in enumerate(ids)])
    np.savez_compressed(out/"speeds.npz",**table)


if __name__=="__main__":
    process(Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4]), int(sys.argv[5]))
