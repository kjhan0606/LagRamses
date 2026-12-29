"""Recover a circular RAR contrast and even velocity harmonics from projected FIRE-2 gas."""
import csv
from pathlib import Path
import numpy as np

from native import frame, unit, SI
from g451_contrast import difference

R = np.arange(7.25,14.,.5)
HOSTS = "m11b m11c m11d m11e m11h m11i m11q m11v".split()
ANGLES = np.arange(0,360,10)
BINS = 14


def read(name):
    with open(name) as f:
        return list(csv.DictReader(f))


def write(name,rows):
    with open(name,"x",newline="") as f:
        table=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def fit(x,y,v,w):
    # Fit neutral mass weighted velocities in bins assuming a known thin plane.
    radius = np.hypot(x,y)
    keep = (radius>=7)&(radius<14)&(w>0)
    ind = np.floor((radius[keep]-7)*2).astype(int)
    w = w[keep]
    c,s = x[keep]/radius[keep],y[keep]/radius[keep]
    co,si = c*c-s*s,2*c*s
    X = np.array([np.ones_like(c),c,s,co,si,co*c-si*s,si*c+co*s])
    def group(values):
        return np.bincount(ind,weights=values,minlength=BINS)
    b = np.stack([group(w*col*v[keep]) for col in X],axis=1)
    gram = np.zeros((BINS,7,7))
    for j in range(7):
        for k in range(j+1):
            gram[:,k,j] = gram[:,j,k] = group(w*X[j]*X[k])
    neff = group(w)**2/np.maximum(group(w*w),1.e-240)
    cond = np.sqrt(np.linalg.cond(gram))
    valid = (neff>=100)&(cond<=10.)
    values = np.full((BINS,7),np.nan)
    if valid.any():
        values[valid] = np.linalg.solve(gram[valid],b[valid,:,None])[:,:,0]
    return values,neff,cond,valid


def verify():
    a = np.arange(150)*2*np.pi/150.
    x,y = (R[:,None]*v for v in (np.cos(a),np.sin(a)))
    v = (8+42*np.cos(a)-3*np.sin(a)+.25*np.cos(2*a)+.4*np.sin(2*a)+1.2*np.sin(3*a))
    coeff,n,cond,good = fit(x.ravel(),y.ravel(),np.tile(v,BINS),np.tile(1+.33*np.sin(a),BINS))
    assert np.all(good)
    np.testing.assert_allclose(coeff,np.tile([8,42,-3,.25,.4,0.,1.2],(BINS,1)),atol=1.e-12)
    assert not fit(x.ravel(),y.ravel(),np.tile(v,BINS),np.zeros(x.size))[3].any()


def run(host,rows,summary):
    with np.load(host+".npz",allow_pickle=False) as f:
        gas = f["gas"]
    z = frame(gas,10.)
    x = unit(np.cross(z,np.eye(3)[np.argmin(abs(z))]))
    y = np.cross(z,x)
    w = gas[:,3]*gas[:,7]
    sel = (w>0)&(np.linalg.norm(gas[:,:3],axis=1)<20.)
    w = w[sel].astype(float)
    xyz = gas[sel,:3]@np.array([x,y,z]).T
    vel = gas[sel,4:7]@np.array([x,y,z]).T
    del gas
    px,py,pz = xyz.T
    vx,vy,vz = vel.T
    rad = np.hypot(px,py)
    thin = abs(pz)<1.
    prior = [a for a in read("kinematics.csv") if a["host"]==host]
    reference = [a for a in read("rings.csv") if a["host"]==host and a["statistic"]=="median" and a["axis"]=="zero"]
    signal = next(a for a in read("response.csv") if a["host"]==host and a["statistic"]=="median" and a["grid"]=="256")
    get = lambda data,key:np.array([float(a[key]) for a in data])
    for data in (prior,reference):
        np.testing.assert_array_equal(get(data,"r_kpc"),R)
    good = get(prior,"passes").astype(bool)
    speed = get(prior,"vphi_kms")
    for j,r in enumerate(R):
        mask = thin&(rad>=r-.25)&(rad<r+.25)
        vphi = (px[mask]*vy[mask]-py[mask]*vx[mask])/rad[mask]
        np.testing.assert_allclose(np.average(vphi,weights=w[mask]),speed[j],rtol=1.e-9)
    bar = get(reference,"bar")
    def D(g):
        return difference(R,R[:6],R[6:],bar,g)["D_dex"]
    d0 = D(SI*speed**2/R)
    dg = D(get(reference,"halo"))
    if good.all():
        np.testing.assert_allclose(d0-dg,float(signal["stream_minus_halo"]),atol=1.e-10)
    shift = float(signal["shift"])
    assert np.isfinite(shift)
    for mode,inc in [("planar",60),("height",60),("sky",45),("sky",60),("sky",75)]:
        values = []
        for angle in ANGLES:
            t,i = np.deg2rad([angle,inc])
            c,s = np.cos(t),np.sin(t)
            X = px*c+py*s
            Y = py*c-px*s
            V = vy*c-vx*s
            if mode!="planar":
                V = V+vz/np.tan(i)
            W = w*thin
            if mode=="sky":
                Y = Y-pz*np.tan(i)
                W = w
            coeff,neff,cond,ok = fit(X,Y,V,W)
            ok &= coeff[:,1]>0
            d = D(SI*coeff[:,1]**2/R) if ok.all() else None
            if d is not None:
                c2 = coeff[6:,3:5].mean(axis=0)
                values.append((d,*c2))
            rows.append(dict(host=host,mode=mode,inclination=inc,azimuth=angle,
                             valid=int(ok.sum()),min_neff=float(neff.min()),
                             max_condition=float(cond.max()) if np.isfinite(cond).all() else None,
                             D_dex=d,outer_cos2_kms=c2[0] if d is not None else None,
                             outer_sin2_kms=c2[1] if d is not None else None))
        rec = dict(host=host,mode=mode,inclination=inc,passes=int(good.sum()),views=len(values),
                   gravity_dex=dg,true_rotation_dex=d0 if good.all() else None,field_shift_dex=shift)
        metrics = dict(min_bias=None,median_bias=None,max_bias=None,rms_bias=None,
                       beyond_shift=None,random_axis_rms_kms=None,median_amplitude_kms=None)
        if values and good.all():
            d,c,s = np.array(values).T
            bias = d-d0
            metrics.update(min_bias=min(bias),median_bias=np.median(bias),max_bias=max(bias),
                    rms_bias=np.sqrt(np.mean(bias*bias)),beyond_shift=int(sum(abs(bias)>abs(shift))),
                    random_axis_rms_kms=np.sqrt(.5*np.mean(c*c+s*s)),
                    median_amplitude_kms=np.median(np.hypot(c,s)))
        summary.append(dict(**rec,**metrics))
    print(host,good.sum(),flush=True)


if __name__=="__main__":
    verify()
    rows,summary = [],[]
    for host in HOSTS:
        run(host,rows,summary)
    assert len(rows)==len(HOSTS)*len(ANGLES)*5
    write("views.csv",rows)
    write("summary.csv",summary)
