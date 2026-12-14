"""Forward the twelve archived circular speeds to seven apparent rotation rings."""
import json
from pathlib import Path

import numpy as np

NODES = np.arange(60.,391.,30.)


def library(kpc,table):
    from ngc2403_external_halo import dm_v2
    archive = json.loads(Path("profile.json").read_text())
    halo = json.loads(Path("halo.json").read_text())
    r = NODES*kpc
    np.testing.assert_allclose(archive["field_radii_kpc"],r,rtol=1e-12)
    if archive["scored_indices"]!=list(range(2,9)) or halo["distance_mpc"]!=4.04:
        raise ValueError("Wrong radius selection")
    w = np.asarray(archive["weights"])
    if w.shape!=(2,7) or np.linalg.matrix_rank(w)!=2:
        raise ValueError("Unexpected bends")
    np.testing.assert_allclose(w.sum(axis=1),0.,atol=1e-12)
    dark = {}
    for label in ("sparc_m_l_0p5","zhang_photometry"):
        group = halo["observations"]["SPARC"]["anchors"][label]
        a, = [h for h in group if h["stellar_offset_dex"]==h["concentration_offset_dex"]==0]
        dark[label] = dm_v2(r,a["dmo_m200c_msun"],a["r200c_kpc"],a["c200c"])
    if (table.shape!=(26,12) or not np.isfinite(table).all() or np.any(table[:,4]<0)
            or np.any(abs(np.hypot(table[:,2],table[:,4])-table[:,6])>.015)):
        raise ValueError("Pressure table inconsistent with circular speed")
    va = table[3::2,4]
    for label,col in (("rotation",2),("circular",6)):
        np.testing.assert_allclose(table[7:20:2,col],archive["observations"][label]["speed_kms"],rtol=1e-10)
    np.testing.assert_array_equal(table[3::2,0],NODES)
    cases = {}
    for s in archive["settings"]:
        key = s["height_kpc"],s["box_kpc"],s["mesh"]
        b = np.square(s["baryon_kms"])
        models = {"qumond":np.square(s["qumond_kms"])}
        models.update({label:b+d for label,d in dark.items()})
        # Check nominal halo normalization against the archived circular-speed metric.
        obs = archive["observations"]["circular"]
        for name,v2 in models.items():
            gap = np.log10(np.square(obs["speed_kms"])/v2[2:9])
            distance = np.linalg.norm(np.linalg.solve(np.linalg.cholesky(obs["cov_dex2"]["diagonal"]),gap))
            anchor = name if name in dark else "zhang_photometry"
            ref = s["scores"]["circular"][anchor]["diagonal"]["full"]
            np.testing.assert_allclose(distance,ref["nominal_nfw" if name in dark else "qumond"],rtol=1e-8)
        cases[key] = models
    if len(archive["settings"])!=8 or set(cases)!={(h,b,n) for h in (.2,.65)
            for b,n in ((64,256),(64,512),(64,1024),(128,1024))}:
        raise ValueError("Incomplete reference grids")
    return cases,w,va


def response(radius,x,sini,sigma,column,sample,flux):
    """Linear hats with solid-body continuation inward and flat continuation outward."""
    if np.any(flux<=0):
        raise ValueError("Empty projected column")
    weight = sigma*sini*np.divide(x,radius,out=np.zeros_like(radius),where=radius>0)
    def average(image):
        return sample(column(image))/flux
    outside = average(sigma*((radius<NODES[0])|(radius>NODES[-1])))
    if not np.isfinite(outside).all() or outside.min() < -1e-8 or outside.max()>1+1e-8:
        raise ValueError("Invalid extrapolation fraction")
    basis = []
    for i,row in enumerate(np.eye(len(NODES))):
        hat = np.interp(radius,NODES,row)
        if i==0:
            hat *= np.minimum(radius/NODES[0],1.)
        basis.append(average(weight*hat))
    return np.array(basis).T,outside.clip(0,1)


def extract(rings,axis,values):
    """Simultaneously estimate one offset and seven signed first harmonics."""
    design = np.column_stack([np.ones(len(axis)),axis[:,None]*(rings[:,None]==np.arange(7))])
    solution,_,rank,_ = np.linalg.lstsq(design,values,rcond=None)
    if rank!=8 or not np.isfinite(solution).all():
        raise ValueError("Incomplete harmonic fit")
    return solution[0],solution[1:]


def compare(library,height,transfer,obs,rings,axis):
    cases,w,va = library
    pixels,outer = transfer
    offset,data = extract(rings,axis,obs)
    _,matrix = extract(rings,axis,pixels)
    if not (np.all(data>0) or np.all(data<0)):
        raise ValueError("Inconsistent rotation sense")
    sign = 1 if data[0]>0 else -1
    data *= sign
    results = []
    for (h,box,mesh),models in cases.items():
        if h!=height:
            continue
        for name,v2 in models.items():
            for drift in (False,True):
                stream2 = v2-va**2 if drift else v2
                if np.any(stream2<=0):
                    raise ValueError("Pressure exceeds available force")
                speed = np.sqrt(stream2)
                apparent = matrix@speed
                if np.any(apparent<=0):
                    raise ValueError("Invalid apparent speeds")
                residual = obs-sign*(pixels@speed)
                results.append(dict(box_kpc=box,mesh=mesh,model=name,pressure=drift,
                    apparent_kms=apparent.tolist(),stream_kms=speed.tolist(),
                    velocity_offset_kms=float(residual.mean()),velocity_rms_kms=float(residual.std()),
                    bend_residual_dex=(w@(2*np.log10(data/apparent))).tolist(),
                    projection_change_dex=(w@(2*np.log10(apparent/speed[2:9]))).tolist()))
    if not results:
        raise ValueError("No matched force model")
    return dict(sense=sign,systemic_kms=float(offset),observed_kms=data.tolist(),
                transfer=matrix.tolist(),extrapolated_flux_mean=[float(outer[rings==j].mean()) for j in range(7)],
                extrapolated_flux_max=[float(outer[rings==j].max()) for j in range(7)],models=results)
