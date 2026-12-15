"""DDO 52. Recompute 3D gravity for the original flux estimates and two stellar M/L values."""

import csv
import json
from pathlib import Path
import sys
import numpy as np

from ddo52_force_resolution import source_inputs, mass_map, radial_fields
from ddo52_fixed_field import M_PER_KPC, PRIMARY, REDUCTIONS, contrast
from ngc2403_external_halo import dm_v2, halo_parameters
from rar_marginal import scale_box, shape, read_csv, checked, SCORE, MESH, FIELD, REFIT

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "results" / "rar_marginal_1759449"
PHOT = ("measured_inner_plus_outer_exponential", "S4G_asymptotic", "Dale_aperture")
ML = (.50,.70)
MESHES = (256,512)
OFFSETS = [(ds,dc) for ds in (-.15,0.,.15) for dc in (-.11,0.,.11)]


def observations():
    """Use exactly the public three rings measured earlier, without refitting."""
    report=json.loads(checked(ARCHIVE,"report.json").read_text())["ddo52"]
    score=json.loads(checked(SCORE,"score.json","results.sha256").read_text())
    v,err,refit=(np.array(report[k]) for k in ("published","error","refit"))
    np.testing.assert_array_equal(PRIMARY,score["primary_arcsec"])
    np.testing.assert_array_equal(v,score["circular_speed_km_s"])
    np.testing.assert_array_equal(err,score["marginal_error_km_s"])
    comp=read_csv(checked(REFIT,"products/comparison.csv"))
    rings=sorted([z for z in comp if float(z["radius_arcsec"]) in PRIMARY],key=lambda z:float(z["radius_arcsec"]))
    np.testing.assert_array_equal([float(z["radius_arcsec"]) for z in rings],PRIMARY)
    np.testing.assert_allclose(refit,[float(z["vcirc_using_published_drift_km_s"]) for z in rings],rtol=1.e-13)
    return v,err,refit


def measurement(r,speed,v,e,refit):
    if not (np.isfinite(speed).all() and np.all(speed>0)):
        raise ValueError("Non-positive circular speed")
    s=2*e/(np.log(10)*v)
    y=np.log10(speed**2/r)
    t=np.log(2)/np.log(3)
    bend=y[1]-(1-t)*y[0]-t*y[2]
    np.testing.assert_allclose(bend,contrast(r,speed**2/r),rtol=0,atol=1.e-13)
    interval=scale_box(v,e,speed)
    lo=max((v-e)/speed)
    hi=min((v+e)/speed)
    if (lo<=hi)!=(interval["inflation"]<=1.):
        raise ValueError("Three-ring intervals inconsistent")
    return dict(v36=speed[0],v72=speed[1],v108=speed[2],bend=bend,
                D_shape=shape(v,s,speed),D_refit_same_weights=shape(refit,s,speed),
                direct_speed_distance=np.linalg.norm((v-speed)/e),
                scale_low=lo,scale_high=hi,**interval)


def old_rows():
    old=read_csv(checked(ARCHIVE,"ddo52.csv"))
    return [z for z in old if z["region"]=="full_ring"]


def run(key, table2=False):
    if key not in REDUCTIONS:
        raise ValueError("Unknown map")
    obs=observations()
    old=old_rows()
    pre=read_csv(checked(MESH,"resolution_rings.csv","results.sha256"))
    compiled=read_csv(checked(FIELD,"predicted_rings.csv","results.sha256"))
    meta,source,light,angles,radii,idx=source_inputs()
    np.testing.assert_array_equal(angles[idx],PRIMARY)
    if source["box_kpc"]!=64. or meta["stars"]["mass_to_light"]!=.5:
        raise ValueError("Unexpected normalization")
    path,mapped,gas=mass_map(meta,key)
    masses=dict(light["mass_Msun_ML05"])
    original=masses[PHOT[0]]
    omitted=meta["stars"]["truncated_mass_msun"]
    np.testing.assert_allclose(mapped+omitted,original,rtol=2.e-12)
    for which in PHOT:
        np.testing.assert_allclose(masses[which],.5*light["flux_mJy"][which]*light["luminosity_Lsun_per_mJy"],rtol=2.e-13)
    # The archived alternative used 4.3 mJy. Table 2 of Dale et al. 2009
    # gives 4.27 +/- 0.58 mJy for UGC04426 at 3.6 microns. Use the original
    # table precision and two separate sensitivity points. Never alter maps.
    photometry=PHOT
    if table2:
        photometry=("Dale_table2","Dale_low","Dale_high")
        for label,flux in zip(photometry,(4.27,4.27-.58,4.27+.58),strict=True):
            masses[label]=.5*flux*light["luminosity_Lsun_per_mJy"]
    r=radii[idx]
    fields,rows=[],[]
    for mesh in MESHES:
        for which in photometry:
            for ml in ML:
                stellar=masses[which]*(ml/.5)
                factor=stellar/original
                # Reweight stars only before solving both Poisson equations. The
                # ring median is nonlinear, so recompute it on each force field.
                radial=radial_fields(path,source,mesh,radii,mapped,gas,stellar_scale=factor)
                baseline=which==PHOT[0] and ml==.5
                tag=dict(weighting=key,mesh=mesh,photometry=which,ml=ml,stellar_factor=factor,
                         stellar_total_msun=stellar,stellar_mesh_msun=mapped*factor,gas_msun=gas)
                for name in ("newtonian","qumond"):
                    g=radial[name]
                    if len(g)!=12 or not np.isfinite(g).all() or np.min(g[idx])<=0:
                        raise ValueError("Invalid field")
                    if baseline:
                        a=[z for z in pre if z["weighting"]==key and z["model"]==name and int(z["mesh"])==mesh]
                        np.testing.assert_array_equal([float(z["angle_arcsec"]) for z in a],angles)
                        np.testing.assert_allclose(g,[float(z["g_m_s2"]) for z in a],atol=1.e-24,rtol=1.e-11)
                        if mesh==256:
                            b=[z for z in compiled if z["weighting"]==key and z["model"]==name]
                            np.testing.assert_array_equal([float(z["angle_arcsec"]) for z in b],angles)
                            np.testing.assert_allclose(g,[float(z["g_radial_m_s2"]) for z in b],atol=1.e-24,rtol=1.e-10)
                for ang,rk,gn,gq in zip(angles,radii,radial["newtonian"],radial["qumond"],strict=True):
                    fields.append(dict(**tag,angle_arcsec=ang,radius_kpc=rk,baryon_si=gn,qumond_si=gq))
                q=np.sqrt(radial["qumond"][idx]*r*M_PER_KPC/1.e6)
                baryon2=radial["newtonian"][idx]*r*M_PER_KPC/1.e6
                def record(name,mode,ds,dc,speed,halo):
                    d=measurement(r,speed,*obs)
                    if baseline:
                        prior,=[z for z in old if z["model"]==name and z["map"]==key and int(z["mesh"])==mesh
                                and float(z["ds"])==ds and float(z["dc"])==dc]
                        for k in ("v36","v72","v108","ratio","bend","D_shape","D_refit_same_weights","inflation"):
                            np.testing.assert_allclose(d[k],float(prior[k]),rtol=1.e-10,atol=1.e-12)
                    rows.append(dict(**tag,model=name,assignment=mode,ds=ds,dc=dc,
                                   m200_msun=halo[0],r200_kpc=halo[1],c200=halo[2],**d))
                record("qumond","none",0.,0.,q,("","",""))
                qrow=rows[-1]
                for mode,mass,offsets in (("held",original,[(0.,0.)]),("reassigned",stellar,OFFSETS)):
                    for ds,dc in offsets:
                        pars=halo_parameters(mass,ds,dc)
                        record("nfw_plus_baryons",mode,ds,dc,np.sqrt(baryon2+dm_v2(r,*pars)),pars)
                print(key,mesh,which,ml,"Q",qrow["inflation"],qrow["D_shape"],"N",
                      rows[-5]["inflation"],rows[-5]["D_shape"],flush=True)
        write(f"rings_{mesh}.csv",[z for z in fields if z["mesh"]==mesh],72)
        write(f"shape_{mesh}.csv",[z for z in rows if z["mesh"]==mesh],66)


def write(file,rows,n):
    if len(rows)!=n:
        raise ValueError("Missing cases")
    with open(file,"x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    if len(sys.argv)>2 and sys.argv[2:]!=["--dale"]:
        raise ValueError("Unknown options")
    run(sys.argv[1],"--dale" in sys.argv)
