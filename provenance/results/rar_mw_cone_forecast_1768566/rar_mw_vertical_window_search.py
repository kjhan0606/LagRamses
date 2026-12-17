"""Search blind Galactic vertical-force apertures under a geometric halo bound."""

from itertools import product
import json
from math import cos, pi, sqrt
import os

import numpy as np
from scipy.special import roots_legendre

from rar_isoquad import Sphere, check_projection, test_axis, write
from rar_mw_vertical import Baryons, POWER_THRESHOLD, SOURCE_FACTOR, WINDOWS, baryon_models

HALF = .25
PAD = .05
LOCAL_SOLAR_R = 8.122
AZIMUTH = 5*pi/180
SHAPE_FLOORS = (.2, .3, .4, .5, .6, .8, 1.)
GRIDS = {"medium": (256,384,512,(-8,6),16), "fine": (512,768,1024,(-8,6),24)}
# Table 3 of Lim et al. 2025, 2305.13358v3. Use numerical midplane
# densities explicitly to avoid an ambiguity in exponential normalization.
# Entries are rho_0 in 0.01 Msun/pc^3, height in kpc, length in kpc, Gaussian.
MCKEE = (
    (2.759,.127,18.24,True),(.537,.105,2.57,True),(.445,.318,18.24,True),
    (.266,.403,18.24,False),(.057,1.590,2.50,False),
    (2.163,.400,2.35,False),(.725,.400,2.35,False),(.286,.384,2.35,False),
    (.179,.140,2.35,False),(.076,.530,2.35,False),(.150,.400,2.35,False),
    (.058,.344,2.35,False),(.575,.426,2.35,False),(.037,.400,2.35,False),
    (.013,.400,2.35,False),
)


def alternate_baryons(radius,height,*,gas_factor=1.,stellar_factor=1.):
    rho = np.zeros(np.broadcast_shapes(radius.shape,height.shape))
    for i,(density,h,length,gaussian) in enumerate(MCKEE):
        density *= gas_factor if i<5 else stellar_factor
        z = height/h
        vertical = np.exp(-z*z if gaussian else -z)
        rho += density*1.e7 * np.exp(-(radius-LOCAL_SOLAR_R)/length)*vertical
    # The tabulated local model omits the bulge; include the independently
    # adopted fiducial Plummer component for the global force calculation.
    bulge = Baryons().bulge_mass
    scale = .65
    rho += 3*bulge*scale**2/(4*pi*(radius**2+height**2+scale**2)**2.5)
    return SOURCE_FACTOR*rho


def footprints():
    # Only the published extent and the three published outer radial profiles
    # define the first support. No velocity or acceleration is read.
    outer = [(r,z) for r,z in product((9.,11.,13.),np.arange(.5,1.51,.25))]
    local = []
    for r,z in product(np.arange(5.5,11.,.5),(1.5,2.,2.5)):
        # A common wedge at +/-5 degrees about the solar radial spoke.
        # Require the full padded rectangular support in both hemispheres
        # to lie inside 3 kpc and conservatively above |z|=1 kpc.
        rr = np.array([r-HALF-PAD,r+HALF+PAD])
        max_dxy = max(rr*rr+LOCAL_SOLAR_R**2-2*rr*LOCAL_SOLAR_R*cos(AZIMUTH))
        if max_dxy+(z+HALF+PAD+.05)**2 < 3.**2 and z-HALF-PAD>=1.:
            local.append((float(r),z))
    return {"outer_profiles":outer, "local_sphere":local}


def quadrature(windows, order):
    nodes,weights=roots_legendre(order)
    r,z=np.meshgrid(nodes,nodes,indexing="ij")
    rr=np.array([a+HALF*r.ravel() for a,b in windows])
    zz=np.array([b+HALF*z.ravel() for a,b in windows])
    ww=np.outer(weights,weights).ravel()*rr/(4*np.array(windows)[:,0,None])
    np.testing.assert_allclose(ww.sum(axis=1),1.,rtol=0,atol=1e-13)
    return rr,zz,ww


def evaluate(sphere, sources, windows, order):
    rr,zz,weights=quadrature(windows,order)
    shape=rr.shape
    radius,height=rr.ravel(),zz.ravel()
    result={}
    for name,source in sources.items():
        newton=sphere.newton(source)
        excess=sphere.excess(newton)
        values=[]
        for f in (newton,excess):
            parts=[sphere.force(f,radius[i:i+4096],height[i:i+4096])[1]
                   for i in range(0,len(radius),4096)]
            restoring=np.concatenate(parts).reshape(shape)
            values.append(np.sum(restoring/zz*weights,axis=1))
        if np.any(values[0]<=0) or not np.isfinite(values).all():
            raise ValueError("Invalid baryon force or aperture")
        result[name]=values
        print(name,"sampled",len(windows),"apertures",flush=True)
    return result


def shape_required(p,q):
    a,b=p[0]-HALF-PAD,q[0]+HALF+PAD
    c,d=p[1]-HALF-PAD,q[1]+HALF+PAD
    if a<=b or c<=0:
        return np.inf
    return sqrt((d*d-c*c)/(a*a-b*b))


def select(families,windows,values):
    bar=np.array([x[0] for x in values.values()])
    excess=np.array([x[1] for x in values.values()])
    total=bar+excess
    if np.any(total<=0):
        raise ValueError("Invalid total restoring field")
    rows=[]
    for footprint,positions in families.items():
        candidates=[]
        for p,q in product(positions,repeat=2):
            if p[0]-q[0]<2*HALF or q[1]-p[1]<2*HALF:
                continue
            required=shape_required(p,q)
            if required>1:
                continue
            i,j=windows.index(p),windows.index(q)
            for family,n in (("original_13",13),("incl_local_baryons",len(values))):
                for mode in ("paired","independent"):
                    total_gap=total[:n,i]-total[:n,j]
                    if mode=="paired":
                        gap=excess[:n,i]-excess[:n,j]
                    else:
                        gap=total_gap-np.max(bar[:n,i]-bar[:n,j])
                    ratio=gap/np.hypot(total[:n,i],total[:n,j])/POWER_THRESHOLD
                    limit=int(np.argmin(ratio))
                    candidates.append(dict(footprint=footprint,family=family,subtraction=mode,
                        p=list(p),q=list(q),q_required=required,min_contrast=float(np.min(gap)),
                        max_contrast=float(np.max(gap)),worst_fractional_precision=float(ratio[limit]),
                        limiting_total_model=list(values)[limit],limiting_contrast=float(gap[limit])))
        for floor in SHAPE_FLOORS:
            for family,mode in product(("original_13","incl_local_baryons"),("paired","independent")):
                cases=[c for c in candidates if c["family"]==family and c["subtraction"]==mode and c["q_required"]<=floor]
                if not cases:
                    rows.append(dict(footprint=footprint,family=family,subtraction=mode,q_floor=floor,pairs=0))
                    continue
                best=max(cases,key=lambda item:item["worst_fractional_precision"])
                rows.append(dict(**best,q_floor=floor,pairs=len(cases),
                                 positive_pairs=sum(c["min_contrast"]>0 for c in cases),
                                 largest_worst_contrast=float(max(c["min_contrast"] for c in cases))))
    return rows


def main():
    if "SLURM_JOB_ID" not in os.environ or not __debug__:
        raise RuntimeError("Run on Grammar with assertions")
    families=footprints()
    windows=sorted(set([*WINDOWS,*(p for positions in families.values() for p in positions)]))
    models=baryon_models()
    sources={name:b.source for name,b in models.items()}
    sources["local_mckee_plus_bulge"]=alternate_baryons
    check_projection()
    results={}
    rows=[]
    for grid,(ell,nmu,perlog,span,order) in GRIDS.items():
        sphere=Sphere(ell,nmu,perlog,span)
        test_axis(sphere,np.array(windows)[:,0],np.array(windows)[:,1])
        values=evaluate(sphere,sources,windows,order)
        results[grid]=(values,select(families,windows,values))
        for name,(b,e) in values.items():
            for (r,z),bp,yp in zip(windows,b,e,strict=True):
                rows.append(dict(grid=grid,model=name,radius_kpc=r,height_kpc=z,baryon=bp,excess=yp))
    prior=results["fine"][0]
    changes={name:float(np.max(abs(np.array(prior[name])-np.array(results["medium"][0][name]))))
             for name in prior}
    write("forces",rows)
    with open("window_search.json","x") as stream:
        json.dump(dict(footprint_windows=families,width_kpc=2*HALF,padding_kpc=PAD,
                       max_aperture_change_medium_to_fine=changes,
                       results={grid:selection for grid,(values,selection) in results.items()}),
                  stream,indent=2,allow_nan=False)
        stream.write("\n")


if __name__=="__main__":
    main()
