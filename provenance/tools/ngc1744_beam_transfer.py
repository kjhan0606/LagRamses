"""Opposite-sector model transfer at the native H I positions."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from ddo52_fixed_field import dm_v2, sha256, write_csv
from ddo52_vector_response import local_projection
from ngc1744_beam_null import ANGLE, KPC_PER_ARCSEC, M_PER_KPC, RADII, contrasts, covariance, smooth
from ngc1744_separation import forecast
from ngc1744_beam_null import beam_weights, PROJECTION, contrast_weights
from ngc1744_streaming import Streaming, density_gradient


def gas_pair(source, tracer, report, coarse_source=False):
    """Bind the fine tracer to either gravity source from the same disc job."""
    digest = sha256(source)
    if digest != report["source_sha256"]:
        raise ValueError("Force and mass source disagree")
    meta = json.loads(source.read_text())
    config = "r10_t00" if coarse_source else "r00_t00"
    if meta["config"] != config or tracer.name != "r00_t00.npz":
        raise ValueError("Require the selected gravity source and the fine tracer")
    norm = meta.get("mass_config",config)
    if norm not in ("r00_t00","r10_t00"):
        raise ValueError("Unknown mass reference")
    hashes = {name+".npz":sha256(tracer.with_name(name+".npz"))
              for name in {config,norm,"r00_t00"}}
    if any(meta["inputs"].get(key) != value for key,value in hashes.items()):
        raise ValueError("Gas source or tracer differs from the source archive")
    fixed = {key:meta[key] for key in ("centre","aligned","fill","ml","aperture_arcsec",
             "sky_sigma","stellar_mass_msun","distance_mpc","helium_factor","flux_factor")}
    fixed["stellar_mass_centre"] = meta.get("stellar_mass_centre",meta["centre"])
    fixed["stellar_scale"] = meta.get("stellar_scale",1.)
    fixed["stellar_inputs"] = {k:v for k,v in meta["inputs"].items()
                               if k not in ("r00_t00.npz","r10_t00.npz")}
    return dict(gravity_config=config, tracer_config="r00_t00",fixed=fixed,
                mass_config=norm, gas_mass_msun=meta["gas_mass_msun"],
                target_config="r10_t00", source_sha256=digest, map_sha256=hashes)


def systemic_null(los, baryons):
    """Fit one velocity zero point per triplet under a centred spherical halo."""
    shape = (2,len(RADII),len(PROJECTION))
    if los.shape!=shape or baryons.shape!=shape:
        raise ValueError("Expected opposite sectors on the fixed apertures")
    indices,_ = contrast_weights(np.log10(RADII),2)
    d = los[0]-los[1]
    q = RADII[:,None]*M_PER_KPC*PROJECTION**2*(baryons[0]-baryons[1])/1.e6
    for idx in indices:
        x = d[idx].ravel()
        y = (d[idx]*(los[0,idx]+los[1,idx])-q[idx]).ravel()
        norm = np.linalg.norm(x)
        if not np.isfinite(y).all() or not 0<norm<np.inf:
            yield None,None
            continue
        v = (x@y)/(2*norm**2)
        yield float(v),float(np.linalg.norm(y-2*v*x)/(2*norm))


def velocities(points,planes,morph,report,flow=None,*,with_baryons=False):
    xy = points*KPC_PER_ARCSEC
    n = report["mesh"]
    indices = xy.T*n/report["box_kpc"]+(n-1)/2
    radius = np.linalg.norm(xy,axis=1)
    unit = np.divide(xy.T,radius,out=np.zeros_like(xy.T),where=radius>0)
    x,y = unit

    def sample(model):
        plane = planes[morph+"_"+model]
        if plane.shape != (2,n,n):
            raise ValueError("Wrong midplane dimensions")
        gx,gy = [map_coordinates(a,indices,order=1,cval=np.nan) for a in plane]
        return -(gx*x+gy*y), gy*x-gx*y

    newton,tangent = sample("newton")
    qumond,_ = sample("qumond")
    interior = np.isfinite(newton) & np.isfinite(tangent) & np.isfinite(qumond)
    local = np.full_like(radius,np.nan)
    local[interior] = local_projection(newton[interior],tangent[interior])
    halo = np.zeros_like(radius)
    r = radius[radius>0]
    halo[radius>0] = dm_v2(r,report["m200_msun"],report["r200_kpc"],report["c200"])*1e6/(r*M_PER_KPC)
    speeds = {}
    flow = flow or Streaming(0.,0.,None)
    for model,force in (("qumond",qumond),("local",local),("nfw",newton+halo)):
        speed = flow.project(radius,force*radius*M_PER_KPC/1e6,x,y)
        speed[~interior] = np.nan
        speeds[model] = speed
    if with_baryons:
        return speeds,~interior,newton
    return speeds,~interior


def apertures():
    rays = (RADII[:,None,None]/KPC_PER_ARCSEC)*np.stack((np.cos(ANGLE),np.sin(ANGLE)),axis=1)
    return np.stack((rays,-rays))


def empirical_beam(points,flux,targets,cov,source_g,baryons,*,centroids=None):
    """Cold scalar RAR at each emitting position, before flux weighting."""
    from ngc1744_rar import empirical_rar

    def project(xy,g):
        radius = np.linalg.norm(xy,axis=-1)
        force = np.full_like(radius,np.nan,dtype=float)
        valid = np.isfinite(g) & (g>0)
        force[valid] = empirical_rar(g[valid])
        unit = np.divide(xy[...,0],radius,out=np.zeros_like(force),where=radius>0)
        return Streaming(0.,0.,None).project(radius*KPC_PER_ARCSEC,
                force*radius*KPC_PER_ARCSEC*M_PER_KPC/1e6,unit,np.zeros_like(unit))

    direct = project(targets,baryons)
    source = project(points,source_g)
    missing = ~np.isfinite(source)
    weights,covered = beam_weights(points,flux,targets,cov)
    lost = weights@missing.astype(float)
    smoothed = weights@np.where(missing,0.,source)
    smoothed[(lost>0)|~covered] = np.nan
    smoothed = smoothed.reshape(direct.shape)
    if centroids is not None:
        centroids.append(smoothed.copy())
    lost[~covered] = np.nan
    lost = lost.reshape(direct.shape)
    for i,(a,b) in enumerate(zip(contrasts(direct,0.),contrasts(smoothed,0.),strict=True)):
        block = smoothed[:,i:i+5:2]
        worst = float(lost[:,i:i+5:2].max())
        yield dict(empirical_direct_los_kms=a["los_sum_kms"],
                   empirical_smoothed_los_kms=b["los_sum_kms"],
                   empirical_side_difference_kms=float((block[0]-block[1]).mean()) if b["complete"] else None,
                   empirical_max_unusable_flux_fraction=worst if np.isfinite(worst) else None)


def transfer(points,flux,planes,morph,report,cov,flow=None,fields=None,halo_bounds=None,*,empirical=False,scalar_centroids=None):
    flow = flow or Streaming(0.,0.,None)
    targets = apertures()
    intrinsic,_,baryons = velocities(targets.reshape(-1,2),planes,morph,report,flow,with_baryons=True)
    baryons = baryons.reshape(targets.shape[:-1])
    nulls = {}
    speeds,outside,source_g = velocities(points,planes,morph,report,flow,with_baryons=True)
    if empirical:
        if flow.sigma_kms or flow.radial_kms:
            raise ValueError("Empirical comparison requires cold circular motion")
        scalar = list(empirical_beam(points,flux,targets,cov,source_g,baryons,centroids=scalar_centroids))
    if fields is not None:
        for model,vel in speeds.items():
            fields.setdefault((morph,model),[]).append(vel)
    def fraction(mask):
        return smooth(points,flux,mask.astype(float),targets,cov)

    edge = fraction(outside)
    side_difference = {}
    curves = {}
    predictions = []
    missing = {}
    for model,vel in speeds.items():
        invalid = ~np.isfinite(vel)
        missing[model] = fraction(invalid)
        los = smooth(points,flux,np.where(invalid,0.,vel),targets,cov)
        los[missing[model]>0] = np.nan
        direct = intrinsic[model].reshape(targets.shape[:-1])
        side_difference[model] = (los[0]-los[1]).mean(axis=1)
        predictions.extend([(model,"direct",direct),(model,"beam",los)])
        nulls[model] = {mode:list(systemic_null(values,baryons))
                        for mode,values in (("direct",direct),("beam",los))}
        curves[model] = (list(contrasts(direct,0.)),
                         list(contrasts(los,0.)))
    if halo_bounds is not None:
        from ngc1744_halo_bound import forecast as halo_forecast
        complete = np.isfinite(edge).all(axis=(0,2))
        diagnostic = dict(morphology=morph,sigma_kms=flow.sigma_kms,radial_kms=flow.radial_kms,
                          **halo_forecast(complete,baryons,predictions))
        if flow.sigma_kms==flow.radial_kms==0:
            from ngc1744_forward_halo import bracket
            weights,_ = beam_weights(points,flux,targets,cov)
            select = np.broadcast_to(complete[None,:,None],edge.shape).ravel()
            diagnostic["forward_cold_halo"] = {
                model:bracket(weights[select],points,source_g,speeds[model],values.ravel()[select])
                for model,mode,values in predictions if mode=="beam"}
        halo_bounds.append(diagnostic)
    for control in ("nfw","local"):
        for i,(q0,q1,c0,c1) in enumerate(zip(*curves["qumond"],*curves[control],strict=True)):
            rings = [i,i+2,i+4]
            row = dict(morphology=morph,control=control,middle_kpc=q0["middle_kpc"],
                       sigma_kms=flow.sigma_kms,radial_kms=flow.radial_kms)
            if empirical:
                row.update(scalar[i])
            for name,values in (("outside",edge),("qumond",missing["qumond"]),("control",missing[control])):
                part = values[:,rings]
                row[name+"_max_unusable_flux_fraction"] = float(part.max()) if np.isfinite(part).all() else None
            for key,label in (("false_accel_m_s2","accel_m_s2"),
                              ("centered_accel_m_s2","centered_accel_m_s2"),
                              ("los_sum_kms","los_kms")):
                before = q0[key]-c0[key] if q0["complete"] and c0["complete"] else None
                after = q1[key]-c1[key] if q1["complete"] and c1["complete"] else None
                row["qumond_smoothed_"+label] = q1[key]
                row["control_smoothed_"+label] = c1[key]
                row["intrinsic_gap_"+label] = before
                row["smoothed_gap_"+label] = after
                row["gap_shift_"+label] = None if before is None or after is None else after-before
            for label,model in (("qumond","qumond"),("control",control)):
                delta = side_difference[model][rings]
                row[label+"_side_difference_kms"] = float(delta.mean()) if np.isfinite(delta).all() else None
                for mode,values in nulls[model].items():
                    prefix = label+"_"+mode+"_"
                    row[prefix+"implied_vsys_kms"],row[prefix+"null_residual_kms"] = values[i]
            yield row


def compare_baseline(rows):
    baseline = {}
    for row in rows:
        key = row["morphology"],row["control"],row["middle_kpc"]
        if row["sigma_kms"] == row["radial_kms"] == 0:
            if key in baseline:
                raise ValueError("Duplicate cold baseline")
            baseline[key] = row
    for row in rows:
        cold = baseline[row["morphology"],row["control"],row["middle_kpc"]]
        for metric in ("accel_m_s2","centered_accel_m_s2","los_kms"):
            for field in ("qumond_smoothed","control_smoothed","smoothed_gap"):
                label = field+"_"+metric
                current, reference = row[label],cold[label]
                row["change_from_cold_"+label] = (current-reference
                                                    if None not in (reference,current) else None)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("products","gas","source","output"):
        p.add_argument(name,type=Path)
    p.add_argument("--coarse-source",action="store_true",
                   help="Use r10 gravity with r00 tracer weights for a mass-map sensitivity test")
    p.add_argument("--sigma",type=float,default=0.)
    p.add_argument("--flow-amplitude",type=float,default=0.)
    args = p.parse_args()
    if not np.isfinite([args.sigma,args.flow_amplitude]).all() or min(args.sigma,args.flow_amplitude)<0:
        p.error("Use finite nonnegative amplitudes in km/s")
    report = json.loads((args.products/"report.json").read_text())
    pairing = gas_pair(args.source,args.gas,report,args.coarse_source)
    archive = Path(__file__).resolve().parents[1]/"results/ngc1744_hi_1737671/measured/summary.json"
    beams = {m["configuration"]:covariance(m) for m in json.loads(archive.read_text())["maps"]}
    cov = beams["r10_t00"]-beams["r00_t00"]
    with np.load(args.gas) as gas, np.load(args.products/"planes.npz") as planes:
        points = np.column_stack((gas["major_arcsec"],gas["minor_arcsec"]))
        gradient = density_gradient(gas["edges_arcsec"],gas["annular_hi_msun"]) if args.sigma else None
        scenarios = [(s,v) for s in dict.fromkeys([0.,args.sigma])
                     for v in dict.fromkeys([0.,args.flow_amplitude,-args.flow_amplitude])]
        fields = {}
        halo_bounds = []
        rows = []
        for morph in ("resolved","circular"):
            for sigma,v in scenarios:
                flow = Streaming(sigma,v,gradient)
                rows.extend(transfer(points,gas["hi_msun"],planes,morph,report,cov,flow,fields,halo_bounds))
        weights,valid = beam_weights(points,gas["hi_msun"],apertures(),cov)
        result = forecast(rows,points,weights,valid,beams["r00_t00"])
        pairing["field"] = {k:report[k] for k in ("mesh","box_kpc","heights_kpc","solver",
                                                   "m200_msun","r200_kpc","c200")}
        pairing["beam_sha256"] = sha256(archive)
        result["gas_pair"] = pairing
        for row in rows:
            row["mass_config"] = pairing["mass_config"]
            row["gravity_config"] = pairing["gravity_config"]
            row["tracer_config"] = pairing["tracer_config"]
        result["spherical_halo_mismatch"] = halo_bounds
        from ngc1744_sampling import stress
        stress(result,points,gas["hi_msun"],apertures(),cov,beams["r00_t00"],
               {k:np.asarray(v) for k,v in fields.items()})
    compare_baseline(rows)
    write_csv(args.output,rows)
    result["transfer_sha256"] = sha256(args.output)
    with args.output.with_suffix(".json").open("x") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
