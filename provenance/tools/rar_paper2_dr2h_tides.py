"""J130235 stellar companion geometry, Newtonian tidal bounds and uniform QUMOND response."""
from pathlib import Path
import csv
import json
import numpy as np
from rar_paper2_wallaby_efe import solve, PRIORS, read

def table(name):
    path, = Path("provenance/results").glob("*/"+name+".csv")
    return read(path)

name="WALLABY J130235-113803"
source, = [s for s in table("candidates") if s["name"]==name]
geometry, = [s for s in table("geometry_summary") if s["name"]==name]
members=table("companions")
assert len(members)==4 and {int(m["pgc"]) for m in members}=={45146,45142,45143,45016}
pa,inc=np.radians([float(geometry["pa_r_deg"]),float(geometry["inclination_r_deg"])])
major=np.array([np.sin(pa),np.cos(pa),0.])
minor=np.array([np.cos(pa),-np.sin(pa),0.])
los=np.array([0.,0.,1.])
vec=np.array([[float(m[k]) for k in ("east","north","away")] for m in members])
theta=np.radians([float(m["angle_deg"]) for m in members])
upper=np.array([float(m["upper_unit_a0"]) for m in members])
strength=np.linalg.norm(vec.sum(axis=0))
np.testing.assert_allclose(np.linalg.norm(vec,axis=1),upper*np.cos(theta/2)**2,rtol=1.e-12)
axes={"isolated":los}
for label,sign in [("tilt_plus",1),("tilt_minus",-1)]:
    side=minor*np.cos(inc)+sign*los*np.sin(inc)
    rotation=np.stack([major,side,np.cross(major,side)])
    np.testing.assert_allclose(rotation@rotation.T,np.eye(3),atol=1.e-14)
    axes[label]=rotation@vec.sum(axis=0)/strength
fields=[(0. if k=="isolated" else strength,k) for k in axes]
baseline={(r["name"],r["prior"],float(r["radius_beams"])):r for r in table("accelerations")
          if r["full_nmesh"]=="256" and float(r["star_height_beams"])==.1}
old={(r["prior"],float(r["radius_beams"])):float(r["g_qumond_mean_m_s2"]) for r in table("efe_rings")
     if r["name"]==name and float(r["external_newton_a0"])==0}
stars,gas=table("stellar_mass_profiles"),table("hi_profiles")
results=[]
summary=dict(strength_a0=strength,directions={k:v.tolist() for k,v in axes.items() if k!="isolated"})
for prior in PRIORS:
    summary[prior]={}
    for n in (256,384):
        rows=solve(source,stars,gas,prior,n,.125,fields,baseline,axes=axes)
        assert len(rows)==18
        iso={r["radius_beams"]:r["g_qumond_mean_m_s2"] for r in rows if r["orientation"]=="isolated"}
        for r in rows:
            radius=r["radius_beams"]
            if n==256:
                np.testing.assert_allclose(iso[radius],old[prior,radius],atol=0,rtol=1.e-9)
            # The companion distance s is at least D sin(theta). Integrate
            # 2 GM/(s-t)^3 along the segment from the centre to a ring point.
            x=np.tan(np.radians(r["radius_arcsec"]/3600))/np.sin(theta)
            assert np.all((0<x)&(x<1))
            bound=np.sum(upper*((1-x)**-2-1))
            g=r["g_qumond_mean_m_s2"]
            r.update(tidal_bound_a0=bound,bound_over_baryons=bound*1.2e-10/r["g_baryon_m_s2"],
                     mean_force_change=g/iso[radius]-1,circular_speed_proxy_change=np.sqrt(g/iso[radius])-1,
                     tangent_over_mean=r["tangent_rms_m_s2"]/g)
        results.extend(rows)
        summary[prior][n]={key:max(abs(r[key]) for r in rows if r["orientation"]!="isolated")
                           for key in ("tidal_bound_a0","bound_over_baryons","mean_force_change",
                                       "circular_speed_proxy_change","tangent_over_mean")}
    coarse,fine=[np.array([r["mean_force_change"] for r in results if r["prior"]==prior and r["nmesh"]==n])
                 for n in (256,384)]
    summary[prior]["max_box_change_in_response"]=float(np.max(abs(coarse-fine)))
with open("tides.csv","x",newline="") as f:
    w=csv.DictWriter(f,fieldnames=results[0],lineterminator="\n")
    w.writeheader()
    w.writerows(results)
Path("summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
