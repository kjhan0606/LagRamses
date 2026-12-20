"""Projection of actual FIRE gas motions onto fixed inclined rings."""
import csv
import sys

import numpy as np
from scipy.ndimage import gaussian_filter
sys.path.insert(0,".")
from native import frame,unit,write

def maps(z,normal,pa,inc,dx):
    # The major axis is X. LOS velocity is positive for circular motion at X>0.
    first = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
    X = np.cos(pa)*first+np.sin(pa)*np.cross(normal,first)
    Y = np.cross(normal,X)
    c,s = np.cos(inc),np.sin(inc)
    los = s*Y+c*normal
    sky = c*Y-s*normal
    u,v = z[:,:3]@X,z[:,:3]@Y
    x,y = u,z[:,:3]@sky
    weights = z[:,3]*z[:,7]
    vlos = z[:,4:7]@los
    radius = np.maximum(np.hypot(u,v),1.e-12)
    cos,sin = u/radius,v/radius
    vt = cos*(z[:,4:7]@Y)-sin*(z[:,4:7]@X)
    rotation = vt*cos*s
    # Nearest sky pixel on a padded grid. Convolve flux and first moment independently.
    n = round(44./dx)
    ix,iy = [np.floor(t/dx+n/2).astype(int) for t in (x,y)]
    assert min(ix.min(),iy.min())>=0 and max(ix.max(),iy.max())<n
    def plane(a):
        return np.bincount(n*ix+iy,weights=a,minlength=n*n).reshape(n,n)
    fields = np.stack([plane(weights*t) for t in (1.,vlos,rotation)])
    np.testing.assert_allclose(fields[0].sum(),weights.sum(),rtol=1.e-11)
    coords = (np.arange(n)-(n-1)/2)*dx
    R = np.hypot(coords[:,None],coords[None,:]/c)
    select = (R>=.5)&(R<10.5)
    bins = np.floor(2*R[select]).astype(int)-1
    f = s*(coords[:,None]/R)[select]
    for beam in (0.,1.,2.):
        blurred = gaussian_filter(fields,(0.,beam/(2.354820045*dx),beam/(2.354820045*dx)),
                                  mode="constant",truncate=4.) if beam else fields
        flux,full,rot = blurred[:,select]
        yield beam,bins,f,flux,full,rot


def project(z,normal,pa,inc,dx):
    for beam,bins,f,flux,full,rot in maps(z,normal,pa,inc,dx):
        def add(values):
            return np.bincount(bins,weights=values,minlength=20)
        den = add(flux*f*f)
        assert den.min()>0
        yield beam,add(full*f)/den,add(rot*f)/den


if __name__=="__main__":
    with open("selection.csv") as f:
        rings = list(csv.DictReader(f))

    views,summary = [],[]
    for label in ("m11i","m11e"):
        gas = np.load(label+"_native.npz",allow_pickle=False)["gas"]
        normal = frame(gas,10.)
        rows = [r for r in rings if r["halo"]==label]
        def col(name):
            return np.array([float(r[name]) for r in rows])
        np.testing.assert_allclose(col("R"),np.arange(.75,10.5,.5))
        keep = col("use")==1
        assert keep.sum()>=3
        for deg in range(0,360,45):
            inc = np.pi/3
            for dx in (.1,.05):
                for beam,full,rot in project(gas,normal,np.deg2rad(deg),inc,dx):
                    for i,r in enumerate(col("R")):
                        views.append(dict(halo=label,angle=deg,beam=beam,pixel=dx,R=r,selected=int(keep[i]),
                                      vlos_fit=full[i],vphi_only=rot[i]))
                    def rms(a):
                        return np.sqrt(np.mean(a[keep]**2))
                    summary.append(dict(halo=label,angle=deg,beam=beam,pixel=dx,used=keep.sum(),
                        total=rms(full-col("v_total")),Q=rms(full-col("v_Q")),
                        intrinsic=rms(full-col("vrot")),nonazimuthal=rms(full-rot),
                        rotation_total=rms(rot-col("v_total")),rotation_Q=rms(rot-col("v_Q"))))
    stats = []
    for label in ("m11i","m11e"):
        for beam in (0.,1.,2.):
            sel = [r for r in summary if (r["halo"],r["beam"],r["pixel"])==(label,beam,.05)]
            assert len(sel)==8
            row = dict(halo=label,beam=beam,n=len(sel),closer_Q=sum(t["Q"]<t["total"] for t in sel))
            for k in ("total","Q","intrinsic","nonazimuthal","rotation_total","rotation_Q"):
                data = [t[k] for t in sel]
                row.update({k+"_min":min(data),k+"_median":np.median(data),k+"_max":max(data)})
            def array(dx):
                return np.array([r["vlos_fit"] for r in views if r["selected"] and
                                 (r["halo"],r["beam"],r["pixel"])==(label,beam,dx)])
            row["pixel_rms"] = np.sqrt(np.mean((array(.1)-array(.05))**2))
            stats.append(row)
    assert np.isfinite([v["vlos_fit"] for v in views]).all()
    write("views",views)
    write("sightlines",summary)
    write("stats",stats)

    # Aperture dependence of the angular momentum direction. Normalizing
    # by the sum of individual magnitudes diagnoses cancellation of streams.
    data = []
    for label in ("m11i","m11e"):
        gas = np.load(label+"_native.npz",allow_pickle=False)["gas"]
        normal = frame(gas,10.)
        r = np.linalg.norm(gas[:,:3],axis=1)
        L = np.cross(gas[:,:3],gas[:,4:7])
        w = gas[:,3]*gas[:,7]
        for lo,hi in [(0,5),(0,10),(0,15),(5,10),(10,15)]:
            sel = (r>=lo)&(r<hi)
            j = w[sel]@L[sel]
            data.append(dict(halo=label,lo=lo,hi=hi,tilt_deg=np.rad2deg(np.arccos(np.clip(normal@unit(j),-1,1))),
                     coherence=np.linalg.norm(j)/(w[sel]@np.linalg.norm(L[sel],axis=1)),
                     retrograde_weight=w[sel & (L@normal<0)].sum()/w[sel].sum()))
    write("axes",data)
    print("NATIVE_VIEWS_VERIFIED")
