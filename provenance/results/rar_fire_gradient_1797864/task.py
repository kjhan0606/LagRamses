"""Where does the sign of the inferred outer rotation gradient come from?"""
import csv
import sys

import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, ".")
from native import SI, frame, unit, write


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def check(a,b,tol=2.e-9):
    np.testing.assert_allclose(a,b,rtol=0.,atol=tol)


def slope(v):
    return np.log(v)@coef if v.min()>0 else np.nan


def dot(a,b):
    return np.einsum("ij,ij->i",a,b)


def sources(gas, normal, w, width):
    # As in rar_fire_tilt.py use a spherical selection independent of plane.
    # The shape axis uses positions alone. Orient its sign with the global spin.
    p,v = gas[:,:3],gas[:,4:7]
    ix = (np.linalg.norm(p,axis=1)/width).astype(int)
    def add(values):
        return np.bincount(ix,weights=w*values)
    m, w2 = add(1.), add(w)
    neff = np.divide(m*m,w2,out=np.zeros_like(m),where=w2>0.)
    cov = np.stack([add(a*b) for a in p.T for b in p.T],axis=1).reshape(-1,3,3)
    eig,axes = np.linalg.eigh(cov)
    spin = np.stack([add(a) for a in np.cross(p,v).T],axis=1)
    good = (neff>=100)&(np.linalg.norm(spin,axis=1)>0)&(eig[:,1]>0)
    spin[~good] = normal
    spin = unit(spin)
    shape = axes[:,:,0].copy()
    shape[shape@normal<0] *= -1.
    shape[~good] = normal
    def tilt(cosine):
        return np.degrees(np.arccos(np.clip(cosine,-1.,1.)))
    for j in range(len(m)):
        shells.append(dict(host=h,width=width,rlo=j*width,neff=neff[j],used=int(good[j]),
                           spin=tilt(spin[j]@normal),shape=tilt(shape[j]@normal),
                           gap=tilt(abs(spin[j]@shape[j])),
                           thickness=np.sqrt(max(eig[j,0],0.)/eig[j,1]) if good[j] else ""))
    return {"shape":shape[ix],"spin":spin[ix]}, good[ix]


def components(axis):
    # Change only the direction of the circular reference, holding its
    # speed at the ORIGINAL cylindrical radius to isolate the tilt.
    phi = unit(np.cross(axis,p))
    er = np.cross(phi,axis)
    delta = dot(vel,phi)-vc
    pieces = [vc[:,None]*(phi-phi0),delta[:,None]*phi,dot(vel,er)[:,None]*er,
              dot(vel,axis)[:,None]*axis]
    check(circular+sum(pieces),vel)
    return pieces


def kernels(dx):
    n = round(44/dx)
    axis = dx*(np.arange(n)-(n-1)/2.)
    sky_r = np.hypot(axis[:,None],axis[None,:]/c)
    f = s*axis[:,None]/sky_r
    mask = np.floor(2*radii)[:,None,None]==np.floor(2*sky_r)
    for beam in (0,1,2):
        a = np.stack([mask*f,mask*f*f])
        if beam:
            a = gaussian_filter(a,(0.,0.)+(beam/(2.354820045*dx),)*2,mode="constant",truncate=4.)
        yield beam,a.reshape(2,len(radii),-1)


def projector(angle,dx,flat):
    a = np.radians(angle)
    X = np.cos(a)*first + np.sin(a)*np.cross(normal,first)
    Y = np.cross(normal,X)
    los = s*Y+c*normal
    n = round(44/dx)
    sky = p@(c*Y) if flat else p@(c*Y-s*normal)
    i,j = [np.floor(t/dx+n/2).astype(int) for t in (p@X,sky)]
    assert min(i.min(),j.min())>=0 and max(i.max(),j.max())<n
    return los,i*n+j


def decompose(parts,gas_v,base):
    # Integrated d log V along the line between the two fitted curves.
    gap = gas_v-base
    factor = np.divide(np.log1p(gap/base),gap,out=1./base,where=gap!=0)
    effect = parts@(factor*coef)
    check(effect.sum(),slope(gas_v)-slope(base))
    return effect


def experiment(angle,dx,flat,beam,adj,axes,good,width):
    los,pixels = projector(angle,dx,flat)
    k1,k2 = adj
    den = k2[:,pixels]@w
    assert den.min()>0
    fit = (k1[:,pixels]*w)/den[:,None]
    gas_v = fit@(vel@los)
    base = fit@(circular@los)
    tag = dict(host=h,angle=angle,dx=dx,flat=int(flat),beam=beam)
    if not flat and beam and dx==.1:
        old = archive[h,angle,beam]
        for k,value in (("gas",gas_v),("total",base)):
            check(value,[float(t[k]) for t in old],1.e-7)
    if min(gas_v.min(),base.min())<=0:
        raise ValueError((tag,gas_v,base))
    if width==1.:
        # Contributions by cylindrical source radius (not fitted radius).
        region = np.digitize(R,[7.,10.])
        terms = []
        for j,zone in enumerate(("inside","annulus","outside")):
            mask = region==j
            val = fit@(((vel-circular)@los)*mask)
            weight = (k2[:,pixels]@(w*mask))/den
            terms.append(val)
            zones.append(dict(**tag,zone=zone,weight_first=weight[0],weight_last=weight[-1],
                              first=val[0],last=val[-1],without=slope(gas_v-val)))
        check(sum(terms),gas_v-base)
        for record,e in zip(zones[-3:],decompose(np.stack(terms),gas_v,base)):
            record["effect"] = e
    missing = np.max(abs(fit[:,~good]).sum(axis=1)/abs(fit).sum(axis=1))
    for label,parts in axes.items():
        values = np.stack([fit@(vec@los) for vec in parts])
        check(values.sum(axis=0)+base,gas_v)
        change = decompose(values,gas_v,base)
        row = dict(**tag,width=width,axis=label,fallback=missing,total=slope(base),gas=slope(gas_v),
                   bias=slope(gas_v)-slope(base),tilted_circular=slope(base+values[0]),
                   rotation_only=slope(base+values[0]+values[1]))
        for key,delta,term in zip(keys,change,values):
            row[key] = delta
            row["without_"+key] = slope(gas_v-term)
        effects.append(row)
        if width==1. and dx==.1:
            for i,r in enumerate(radii):
                rings.append(dict(**tag,axis=label,r=r,gas=gas_v[i],total=base[i],
                                  **dict(zip(keys,values[:,i]))))

radii = np.arange(7.25,10.,.5)
x = np.log(radii)
x -= x.mean()
coef = x/(x@x)
s,c = np.sin(np.pi/3),np.cos(np.pi/3)
keys = ("tilt","azimuthal","radial","vertical")
effects, rings, zones, shells = [], [], [], []
archive = {}
for row in read("rotation"):
    archive.setdefault((row["host"],int(row["angle"]),int(row["beam"])),[]).append(row)
angles = {}
for (h,a,b),rows in archive.items():
    np.testing.assert_array_equal([float(t["r"]) for t in rows],radii)
    if b==2 and int(rows[0]["regular"]) and int(rows[0]["valid"]):
        angles.setdefault(h,[]).append(a)
assert angles=={"m11b":list(range(0,360,45)),"m11c":[45],"m11h":[90]}
# Additional opposite views change the near side while keeping the major axis.
for dx in (.1,.05):
    operators = dict(kernels(dx))
    for h in sorted(angles):
        with np.load(h+".npz",allow_pickle=False) as f:
            gas = f["gas"].astype(float)
        p,vel = gas[:,:3],gas[:,4:7]
        w = gas[:,3]*gas[:,7]
        normal = frame(gas,10.)
        first = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
        phi0 = unit(np.cross(normal,p))
        R = np.linalg.norm(np.cross(normal,p),axis=1)
        nodes = np.arange(1,161)/8
        curve = [t for t in read("m11c" if h=="m11c" else "core") if t.get("halo",h)==h and int(t["n"])==512]
        curve.sort(key=lambda t:float(t.get("R",t.get("radius"))))
        np.testing.assert_array_equal(nodes,[float(t.get("R",t.get("radius"))) for t in curve])
        speed = np.sqrt(nodes*np.array([float(t["total"]) for t in curve])/SI)
        vc = np.interp(R,np.r_[0.,nodes],np.r_[0.,speed])
        circular = vc[:,None]*phi0
        used = sorted(set(angles[h]+[(a+180)%360 for a in angles[h]]))
        for width in ((1.,.5,2.) if dx==.1 else (1.,)):
            shell_axes,good = sources(gas,normal,w,width)
            pieces = {k:components(axis) for k,axis in shell_axes.items()}
            if width==1.:
                pieces["fixed"] = components(np.broadcast_to(normal,p.shape))
            for a in used:
                for flat in ([False,True] if width==1. else [False]):
                    for beam,adj in operators.items():
                        if width!=1. and beam!=2:
                            continue
                        experiment(a,dx,flat,beam,adj,pieces,good,width)
            del pieces,shell_axes
        print(h,dx,flush=True)
    del operators,adj
assert len(rings)==12*2*3*3*6
assert len(effects)==12*(2*2*3*3+4)
assert len(zones)==12*2*2*3*3
for t in effects:
    if t["axis"]=="fixed":
        check(t["tilt"],0.)
# The duplicated width=1 shell census at the finer pixel size is independent
# of the projection and must coincide exactly.
unique = {}
for t in shells:
    k = t["host"],t["width"],t["rlo"]
    if k in unique:
        assert t==unique[k]
    unique[k] = t
write("shells",list(unique.values()))
write("effects",effects)
write("zones",zones)
write("rings",rings)
print("FIRE_GRADIENT_VERIFIED")
