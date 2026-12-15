"""Test the halo mass assigned to the NGC 7793 disc on the original twelve rings."""
import csv
from pathlib import Path
import json

import numpy as np
from scipy.integrate import simpson

from ngc2403_external_halo import halo_parameters
from ngc2403_fr02_periodic_boxes import solve_disc
from rar_ring_projection import KPC, measure, nfw
from rar_marginal import vertices, limits, box, dual
from rar_continuous_halo import halo_mesh, sensitivity
from rar_pilot_curvature import components, shares

def read(name):
    return json.loads(Path(name).read_text())


def mass(data,contract):
    """Integral of the exact interpolated input disc before grid sampling."""
    radius=data[:,0]*64.
    surface=data[:,1]/contract["surface_density_factor_per_msun_pc2"]
    if np.min(surface)<0 or radius[0]!=0 or surface[-1]!=0 or np.min(np.diff(radius))<=0:
        raise ValueError("Invalid radial profile")
    left,right=radius[:-1],radius[1:]
    val=np.sum(np.diff(radius)*((2*left+right)*surface[:-1]+(left+2*right)*surface[1:])/6)
    samples=np.linspace(0,25,5001)
    check=simpson(samples*np.interp(samples,radius,surface),x=samples)
    np.testing.assert_allclose(check,val,rtol=1.e-13)
    return float(val*2*np.pi*1.e6)


def calibrations(stars,contract):
    profile=mass(stars,contract)
    meta=read("halo.json")
    luminosity=meta["sparc_luminosity_lsun_3p6um"]
    if contract["stellar_ml"]!=.5 or luminosity!=7.05e9:
        raise ValueError("NGC 7793 light input")
    targets=dict(meta["stellar_mass_anchors_chabrier_msun"],integral=profile,
                 catalogue=luminosity*.5)
    ans={}
    for key,ms in targets.items():
        trial=[halo_parameters(ms,shift,0.) for shift in (.15,0.,-.15)]
        ans[key]=dict(mass_msun=[a[0] for a in trial],nominal_r_kpc=trial[1][1],nominal_c=trial[1][2])
    return targets,ans


def conservative(r,b,q,s,masses):
    lo,hi,field=box(r,b,q,masses,256)
    x=np.log10(r)
    w,ids=vertices(x,s,2)
    assert len(ids)==495
    for f in (field[0,0],field[-1,-1],nfw(r,b,q,masses[1],0.)[0]):
        np.testing.assert_allclose(np.max(abs(w@f)),dual(x,s,f,2),rtol=1.e-8,atol=2.e-8)
    l,h,_,_=limits(lo,hi,field,w)
    end=(np.eye(len(r))[-1]-np.eye(len(r))[0])/(s[0]+s[-1])
    a,c,_,_=limits(lo,hi,field,end[None,:])
    return float(max(0.,a[0],-c[0])),float(max(-l.min(),h.max()))


def main():
    groups=read("rings.json")
    data,=[v for v in groups if v["galaxy"]=="NGC7793"]
    r,v,e,w=[np.array(data[k]) for k in ("r_kpc","speed_kms","sigma_kms","rows")]
    if w.shape!=(6,12) or not np.all(np.diff(r)>0) or np.linalg.matrix_rank(w)!=5:
        raise ValueError("Different ring selection")
    triplets=[np.flatnonzero(row!=0) for row in w]
    if any(len(ix)!=6 for ix in triplets):
        raise ValueError("Overlap within a pair")
    cov=sensitivity(r,v,e)
    sigma=np.sqrt(np.diag(cov["diagonal"]))
    control=np.genfromtxt("compiled_resolution_radii.csv",names=True,delimiter=",")
    np.testing.assert_array_equal(r,control["radius_kpc"][:12])
    np.testing.assert_array_equal(v,control["vobs_km_s"][:12])
    contract=read("source_contract.json")
    stars,gas=(np.loadtxt(f"{name}_profile_code.dat",skiprows=1) for name in ("star","hi"))
    targets,phot=calibrations(stars,contract)
    for k,cal in data["photometry"].items():
        for z in cal:
            np.testing.assert_allclose(phot[k][z],cal[z],rtol=1.e-12)
    inputs=dict(stellar_masses=targets,photometry=phot,gas_mass=mass(gas,contract),
                star_height=64*contract["star_exp_scaleheight_code"],gas_height=64*contract["gas_exp_scaleheight_code"])
    inputs["ddo154_star_height"]=64*read("ddo154_contract.json")["star_exp_scaleheight_code"]
    out=[]
    fields=[]
    for size,n in [(64,256),(64,512),(64,1024),(128,1024)]:
        print("Starting",size,n,flush=True)
        masses,vb,q=solve_disc(stars,gas,dict(contract,stellar_mass_to_light=.5),.5,n//2,r,
                               3.8707679655184575e15,4,dx=size/(64.*n))
        b=vb*vb
        row=dict(box_kpc=size,mesh=n,stellar_mass=masses[0],gas_mass=masses[1],
                 baryon_kms2=b.tolist(),qumond_kms=q.tolist())
        if n<=512:
            for key,field in (("gbar",b),("gqumond",q*q)):
                ref=control[f"{key}_{n}_m_s2"][:12]
                rel=field*1.e6/(KPC*r)/ref-1.
                row[key+"_max_relative"]=float(np.max(abs(rel)))
                if max(abs(rel))>1.e-8:
                    raise ValueError("Compiled field mismatch "+str(row))
        if n==512:
            np.testing.assert_allclose(b,data["baryon_kms2"],rtol=1.e-8)
            np.testing.assert_allclose(q,data["qumond_kms"],rtol=1.e-8)
        offset=[float(abs(np.log10((b[j]/r[j])/(b[k]/r[k])))) for _,j,_,_,k,_ in triplets]
        row.update(offset_dex=offset,pairs_passing=int(sum(x<=.05 for x in offset)))
        fields.append(row)
        working=dict(data,baryon_kms2=b.tolist(),qumond_kms=q.tolist(),photometry=phot)
        direct={(a["anchor"],a["covariance"]):a for a in measure(working)}
        for name,cal in phot.items():
            mass_range=cal["mass_msun"]
            _,_,u,envelope=halo_mesh(r,b,q,w,mass_range[::2],128)
            el,qu=conservative(r,b,q,sigma,mass_range)
            for key,c in cov.items():
                frac=shares(u,envelope,*components(r,w,c))
                ref=direct[name,key]
                for field in ("bend_in_shape","slope_in_shape"):
                    for what in ("sample_min","sample_max"):
                        np.testing.assert_allclose(frac[field][what],ref[field][what],rtol=1.e-8,atol=1.e-12)
                if n==512 and name in data["photometry"]:
                    old,=[item for item in csv.DictReader(Path("same_halo.csv").read_text().splitlines())
                          if item["anchor"]==name and item["covariance"]==key and float(item["tolerance_dex"])==.05]
                    np.testing.assert_allclose(float(old["sampled_max_bend_share"]),
                                               frac["bend_in_shape"]["sample_max"],rtol=1.e-8)
                out.append(dict(box=size,mesh=n,anchor=name,covariance=key,
                                passing=row["pairs_passing"],max_offset=max(offset),
                                sample_max=frac["bend_in_shape"]["sample_max"],
                                share_upper=frac["bend_in_shape"]["upper"],slope_lower=frac["slope_in_shape"]["lower"],
                                shape_lower=frac["bend_in_shape"]["denominator_distance_min_bounds"][0],
                                bend_upper=ref["bends"]["upper"],perp_upper=ref["residual"]["upper"],
                                endpoint_lower=el,quartet_upper=qu))
    for path,obj in (("profiles.json",fields),("calibration.json",inputs)):
        Path(path).write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
    with Path("sensitivity.csv").open("x") as fp:
        writer=csv.DictWriter(fp,fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)
    if len(out)!=32 or not all(np.isfinite(val) for row in out for val in row.values() if not isinstance(val,str)):
        raise ValueError("Incomplete analysis")
    summary=[]
    for n in (256,512,1024):
        for key in cov:
            for a in (True,False):
                t=[item for item in out if item["mesh"]==n and item["covariance"]==key and
                   (item["anchor"] in data["photometry"])==a]
                summary.append(dict(mesh=n,calibration="original" if a else "matched",error=key,
                                    passing=min(y["passing"] for y in t),max_offset=max(y["max_offset"] for y in t),
                                    **{k:(max if k.endswith("upper") else min)(y[k] for y in t)
                                       for k in ("share_upper","perp_upper","endpoint_lower","quartet_upper","slope_lower")}))
    Path("summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
