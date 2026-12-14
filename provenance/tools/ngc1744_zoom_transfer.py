"""Apply the fixed NGC 1744 H I sampling to a simulated gas disc."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from ngc1744_beam_transfer import apertures, beam_weights, contrasts, covariance, sha256
from ngc1744_disc import DISTANCE_MPC
from ngc1744_source import KPC_PER_ARCSEC
from rar_zoom_gas_rotation import read_gas
from rar_zoom_ring_forces import leaf_forces, take_cells
from ramses_snapshot_units import M_PER_KPC, physical_units
from ngc1744_halo_bound import forecast

INC = np.deg2rad(62.)
BEAMS = Path(__file__).resolve().parents[1]/"results/ngc1744_hi_1737671/measured/summary.json"


def frame(normal, major, side):
    """Major points along the receding axis. Both near-side choices are explicit."""
    n, x = (np.asarray(v, dtype=float) for v in (normal, major))
    if any(v.shape != (3,) or not 0 < np.linalg.norm(v) < np.inf for v in (n,x)):
        raise ValueError("Invalid disc axes")
    n, x = n/np.linalg.norm(n), x/np.linalg.norm(x)
    if abs(x@n) > 1.e-10 or side not in (-1, 1):
        raise ValueError("Require perpendicular axes and a signed viewing side")
    y = np.cross(n,x)
    return np.stack([x,y]), np.sin(INC)*y + side*np.cos(INC)*n


def sample(snapshot, xy, center, normal, major, side, bulk, *, force_only=False, components=None, include_vertical=False):
    axes, los = frame(normal, major, side)
    center, bulk = map(np.asarray, (center, bulk))
    if center.shape != (3,) or not np.all((center>=0)&(center<1)) or bulk.shape != (3,) or not np.isfinite(bulk).all():
        raise ValueError("Invalid centre or bulk velocity")
    displacement = (xy*KPC_PER_ARCSEC)@axes
    radius = np.linalg.norm(displacement,axis=1)
    with h5py.File(snapshot, "r") as h:
        attrs = h["header"].attrs
        a, box, h0, length, boundary = [float(np.asarray(attrs[k]).item()) for k in
                                        ("aexp","boxlen_ini","h0","boxlen","nboundary")]
        if not np.isfinite([a,box,h0]).all() or min(a,box,h0)<=0 or length!=1 or boundary!=0:
            raise ValueError("Expected periodic cosmological unit box")
        units = physical_units(snapshot,a,box,h0)
        if not np.isfinite(radius).all() or radius.max() >= units.box_kpc/2:
            raise ValueError("Invalid disc extent")
        positions = (center+displacement/units.box_kpc)%1
        points = np.vstack([center, np.minimum(positions,np.nextafter(1.,0.))])
        levels, rows, force = leaf_forces(h,points,*(int(np.asarray(attrs[k]).item())
                                                  for k in ("levelmin","nlevelmax")))
        if not force_only:
            _, velocity, _, gamma = read_gas(h,levels[1:],rows[1:],take_cells)
    unit = units.box_kpc*M_PER_KPC/units.time_seconds/1000
    # -r dot (g-g0) in squared physical velocity units.
    squared = -np.sum((force[1:]-force[0])*displacement,axis=1)*unit**2/units.box_kpc
    same = (levels[1:]==levels[0]) & (rows[1:]==rows[0])
    info = dict(scale_factor=a,unit_source=units.source,physical_box_kpc=units.box_kpc,
                time_unit_seconds=units.time_seconds,velocity_unit_kms=unit,los=los.tolist(),
                center_leaf_samples=int(same.sum()),
                maximum_leaf_kpc=float(units.box_kpc/np.exp2(levels[1:]).min()))
    if force_only:
        # Retain signed baryonic forces, including outward accelerations.
        inward = np.full_like(squared,np.nan)
        valid = (radius>0)&~same
        inward[valid] = squared[valid]*1.e6/(radius[valid]*M_PER_KPC)
        return inward,info
    flow = velocity*unit-bulk
    gas = flow@los
    circular = np.full_like(gas,np.nan)
    ok = (squared>0)&(radius>0)&~same
    circular[ok] = np.sqrt(squared[ok])*np.sin(INC)*xy[ok,0]*KPC_PER_ARCSEC/radius[ok]
    if not np.isfinite(gas).all():
        raise ValueError("Invalid gas velocities")
    if components is not None:
        direction = np.divide(displacement,radius[:,None],out=np.zeros_like(displacement),
                              where=radius[:,None]>0)
        n = np.cross(*axes)
        tangent = np.cross(n,direction)
        def projected(axis):
            return np.sum(flow*axis,axis=1)*(axis@los)
        components.update(radial=projected(direction),vertical=(flow@n)*(n@los),
                          azimuthal_excess=projected(tangent)-circular)
        for vector in components.values():
            vector[~ok] = np.nan
    fields = dict(gas=gas,circular=circular)
    if include_vertical:
        # The gas projection remains defined even without a cold circular orbit.
        n = np.cross(*axes)
        fields["vertical_los"] = (flow@n)*(n@los)
    return fields,dict(info,gamma=gamma)


def fixed_fields(snapshot, xy, cutout, *, anchor_level=None, center, normal, major, side, bulk):
    """Use the same simulation baryons and the actual tracer locations for each solve."""
    from rar_zoom_source import extract, point_forces
    level, mesh = cutout
    b, dm, meta = extract(snapshot, center, level, mesh, anchor_level=anchor_level)
    if meta["mass_msun"]["cdm"] <= 0:
        raise ValueError("Require CDM for the reconstructed halo")
    axes, los = frame(normal, major, side)
    offset = xy*KPC_PER_ARCSEC
    r = np.linalg.norm(offset, axis=1)
    direction = np.divide(offset,r[:,None],out=np.zeros_like(offset),where=r[:,None]>0)
    radial = direction@axes
    at = np.asarray(meta["center_grid"]) + (offset@axes)/meta["cell_kpc"]
    fields = point_forces(b, dm, meta, at, radial)
    gbar = fields.pop("baryon")
    gbar[r==0] = np.nan
    projection = (direction[:,0,None]*axes[1]-direction[:,1,None]*axes[0])@los
    speeds = {}
    for key, inward in fields.items():
        speed = np.full_like(r,np.nan)
        ok = (inward>0)&(r>0)
        speed[ok] = np.sqrt(inward[ok]*r[ok]*M_PER_KPC/1.e6)*projection[ok]
        speeds[key] = speed
    return speeds, gbar, meta


def ordering_shifts(cases):
    """Bound the change in the cost of shell positivity, in km/s."""
    lookup = {c["model"]+"_"+c["sampling"]:c.get("ordering_cost_kms") for c in cases}
    def difference(first, second):
        a,b = lookup[first],lookup[second]
        if a is None or b is None:
            return None
        return [a["lower"]-b["upper"],a["upper"]-b["lower"]]
    shifts = dict(gas_minus_circular_direct=difference("gas_direct","circular_direct"),
                gas_minus_circular_beam=difference("gas_beam","circular_beam"),
                gas_beam_minus_direct=difference("gas_beam","gas_direct"),
                circular_beam_minus_direct=difference("circular_beam","circular_direct"))

    if "qumond_direct" in lookup:
        for mode in ("direct","beam"):
            for a,b in (("qumond","halo"),("halo","circular"),("qumond","gas")):
                shifts[f"{a}_minus_{b}_{mode}"] = difference(a+"_"+mode,b+"_"+mode)
    return shifts


def forward_shifts(fits, targets):
    """Compare shell costs on identical beam rows, allowing a free systemic offset."""
    shifts = {}
    for a,b in (("gas","circular"),("qumond","halo"),("halo","circular"),("qumond","gas")):
        if a not in fits or b not in fits:
            continue
        key = a+"_minus_"+b
        shifts[key] = None
        if any(fits[k]["status"]!="bracket" for k in (a,b)):
            continue
        left,right = (fits[k]["ordering_cost_kms"] for k in (a,b))
        # Each minimax residual changes by at most half the range of
        # the centroid differences. This also holds for loose LP brackets.
        span = float(np.ptp(targets[a]-targets[b]))
        lo = max(-span,left["lower"]-right["upper"])
        hi = min(span,left["upper"]-right["lower"])
        if lo>hi:
            raise ValueError("Inconsistent paired shell bounds for "+key)
        shifts[key] = dict(lower=lo,upper=hi,centroid_difference_range=span)
    return shifts


def motion_contrasts(rows, predictions, components, weights, coverage):
    """Split linear and quadratic contrasts along the circular-to-gas segment."""
    series = {(name,mode):values for name,mode,values in predictions}
    fields = ("los_sum_kms","false_accel_m_s2","centered_accel_m_s2")
    points = weights.shape[1]
    limits = {}
    for mode in ("direct","beam"):
        gas,cold = (series[k,mode] for k in ("gas","circular"))
        midpoint = .5*(gas+cold)
        total = np.zeros_like(gas)
        for name,vector in components.items():
            if mode=="beam":
                source = vector[:points]
                missing = ~np.isfinite(source)
                projected = weights@np.where(missing,0.,source)
                projected[~coverage | ((weights@missing.astype(float))>0)] = np.nan
                complete = coverage.reshape(gas.shape).all(axis=(0,2))
                selected = projected.reshape(gas.shape)[:,complete,:]
                limits[name] = (float(np.ptp(selected)) if selected.size and
                                np.isfinite(selected).all() else None)
            else:
                projected = vector[points:]
            delta = projected.reshape(gas.shape)
            total += delta
            # Polarization shares quadratic cross terms equally between components.
            plus = contrasts(midpoint+.5*delta,0.)
            minus = contrasts(midpoint-.5*delta,0.)
            for row,a,b in zip(rows,plus,minus,strict=True):
                for field in fields:
                    part = row[field].setdefault("motion_"+mode,{})
                    part[name] = None if a[field] is None or b[field] is None else a[field]-b[field]
        if not np.allclose(total,gas-cold,equal_nan=True,rtol=1.e-10,atol=1.e-9):
            raise ValueError("Projected gas components do not reconstruct gas minus circular")
    return limits


def vertical_parity(rows, predictions, vertical, weights, coverage):
    """Reflect only the LOS normal component, keeping the thin-disc tracer fixed."""
    n = weights.shape[1]
    if not np.isfinite(vertical).all():
        raise ValueError("Nonfinite vertical projection")
    beam = weights@vertical[:n]
    beam[~coverage] = np.nan
    for model,mode,gas in predictions:
        if model != "gas":
            continue
        dz = (beam if mode=="beam" else vertical[n:]).reshape(gas.shape)
        planar = gas-dz
        # Form contrasts after beam averaging velocities. Squaring and averaging
        # do not commute. Even leakage survives a mean over both viewing sides.
        for row,flat,flip in zip(rows,contrasts(planar,0.),contrasts(planar-dz,0.),strict=True):
            for field in ("los_sum_kms","false_accel_m_s2","centered_accel_m_s2"):
                values = row[field]
                direct = values["gas_"+mode]
                reverse,base = flip[field],flat[field]
                valid = None not in (direct,reverse,base)
                result = dict(planar=base,reflected=reverse,
                              odd=(direct-reverse)/2 if valid else None,
                              even_leakage=(direct+reverse)/2-base if valid else None)
                q,h = (values.get(name+"_"+mode) for name in ("qumond","halo"))
                if "halo_"+mode in values:
                    # Positive means closer to QUMOND in this one scalar contrast.
                    def margin(value):
                        return None if None in (value,q,h) else abs(value-h)-abs(value-q)
                    m1,m2 = margin(direct),margin(reverse)
                    result.update(margin=m1,reflected_margin=m2,planar_margin=margin(base),
                                  closer_model_reverses=None if None in (m1,m2) else
                                  (m1<0<m2 or m2<0<m1))
                values["vertical_"+mode] = result


def diagnostic(snapshot, points, flux, cov, *, baryon_snapshot=None, cutout=None, anchor_level=None, frozen_scores=None, **geometry):
    if frozen_scores is not None and cutout is None:
        raise ValueError("Frozen scores require a matched cutout")
    if anchor_level is not None and cutout is None:
        raise ValueError("Anchor level requires a cutout")
    if cutout is not None and baryon_snapshot is not None:
        raise ValueError("Select only one baryon reference")
    if points.shape!=(len(flux),2) or flux.ndim!=1 or not np.isfinite(points).all() or not np.any(flux>0):
        raise ValueError("Invalid tracer sample")
    targets = apertures()
    weights, coverage = beam_weights(points,flux,targets,cov)
    xy = np.vstack([points,targets.reshape(-1,2)])
    components = {}
    fields, info = sample(snapshot,xy,components=components,include_vertical=True,**geometry)
    vertical = fields.pop("vertical_los")
    if cutout is not None:
        extra, inward, meta = fixed_fields(snapshot,xy,cutout,anchor_level=anchor_level,**geometry)
        fields.update(extra)
        gbar = inward[len(points):]
        reference_info = dict(cutout=meta, assumption="Periodic fixed baryons, no imposed external field")

    shape = targets.shape[:-1]
    curves = {}
    predictions = []
    for name, vector in fields.items():
        source, intrinsic = vector[:len(points)], vector[len(points):]
        missing = ~np.isfinite(source)
        projected = weights@np.where(missing,0.,source)
        lost = weights@missing.astype(float)
        projected[~coverage | (lost>0)] = np.nan
        info[name+"_missing_apertures"] = int(np.count_nonzero(~np.isfinite(projected)))
        info[name+"_max_unsupported_light_fraction"] = float(lost.max()) if coverage.any() else None
        for mode, values in (("direct",intrinsic),("beam",projected)):
            predictions.append((name,mode,values.reshape(shape)))
            curves[name+"_"+mode] = list(contrasts(values.reshape(shape),0.))
    rows = []
    for group in zip(*curves.values(),strict=True):
        values = dict(zip(curves,group,strict=True))
        row = {k:float(group[0][k]) for k in ("inner_kpc","middle_kpc","outer_kpc")}
        for field in ("false_accel_m_s2","centered_accel_m_s2","los_sum_kms"):
            v = {name:record[field] for name,record in values.items()}
            def diff(x,y):
                return None if v[x] is None or v[y] is None else v[x]-v[y]
            row[field] = dict(v, gas_beam_shift=diff("gas_beam","gas_direct"),
                              circular_beam_shift=diff("circular_beam","circular_direct"),
                              gas_minus_circular_direct=diff("gas_direct","circular_direct"),
                              gas_minus_circular_beam=diff("gas_beam","circular_beam"))
            if cutout is not None:
                for mode in ("direct","beam"):
                    for a,b in (("qumond","halo"),("halo","circular"),("qumond","gas")):
                        row[field][f"{a}_minus_{b}_{mode}"] = diff(a+"_"+mode,b+"_"+mode)
        rows.append(row)
    result = dict(snapshot=str(snapshot.resolve()), geometry=geometry, sampling=info, triplets=rows)
    vertical_parity(rows,predictions,vertical,weights,coverage)
    result["vertical_projection"] = dict(
        assumption="Reverse LOS normal component at fixed midplane positions and HI weights",
        odd="Half the original minus reflected gas contrast difference",
        even_leakage="Mean of both gas contrasts minus the planar contrast",
        margin="Absolute distance to reconstructed halo minus absolute distance to QUMOND",
        units="Same as parent contrast. Strict sign changes have no significance threshold.")
    if components:
        result["motion_shell_cost_change_limits_kms"] = motion_contrasts(
            rows,predictions,components,weights,coverage)
    if frozen_scores is not None:
        from ngc1744_zoom_score import transfer
        result["frozen_scores"] = transfer(frozen_scores,gbar.reshape(shape),predictions,rows)
    if baryon_snapshot is not None:
        if baryon_snapshot.samefile(snapshot):
            raise ValueError("Require a separate Newtonian baryon force solve")
        inward,reference = sample(baryon_snapshot,xy,force_only=True,**geometry)
        gbar = inward[len(points):]
        for key in ("scale_factor","physical_box_kpc","time_unit_seconds"):
            if not np.isclose(info[key],reference[key],rtol=1.e-12,atol=0.):
                raise ValueError("Mismatched baryon reference "+key)
        reference_info = dict(baryon_snapshot=str(baryon_snapshot.resolve()),baryon_sampling=reference,
                              assumption="Newtonian force of identical baryons, to be verified from run provenance")
    if baryon_snapshot is not None or cutout is not None:
        # Identical flux support for the direct and beam estimates. Never
        # drop a ring based on velocities or the sign of the baryon field.
        complete = coverage.reshape(shape).all(axis=(0,2))
        report = forecast(complete,gbar.reshape(shape),predictions)
        report.update(**reference_info, ordering_shifts_kms=ordering_shifts(report["cases"]))
        from ngc1744_forward_halo import bracket
        select = np.broadcast_to(complete[None,:,None],shape).ravel()
        mixed = {model:values.ravel()[select] for model,mode,values in predictions if mode=="beam"}
        selected_weights = weights[select]
        fits = {model:bracket(selected_weights,points,inward[:len(points)],
                              fields[model][:len(points)],values)
                for model,values in mixed.items()}
        report["forward_cold_halo"] = fits
        report["forward_ordering_shifts_kms"] = forward_shifts(fits,mixed)
        result["spherical_halo_mismatch"] = report
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("snapshot","gas_map","source_report","output"):
        cli.add_argument(key,type=Path)
    for key in ("center","normal","major","bulk"):
        cli.add_argument("--"+key,nargs=3,type=float,required=True)
    cli.add_argument("--side",type=int,choices=(-1,1),required=True)
    cli.add_argument("--anchor-level",type=int,help="Align the cutout centre to the baseline level")
    reference = cli.add_mutually_exclusive_group()
    reference.add_argument("--cutout",type=int,nargs=2,metavar=("LEVEL","MESH"),
                           help="Compute baryon, QUMOND and total Newtonian fields from the hydro snapshot")
    reference.add_argument("--baryon-snapshot",type=Path,
                     help="Newtonian force snapshot for the same baryon distribution, excluding CDM")
    cli.add_argument("--frozen-scores",type=Path,help="Precomputed los_equal_gbar.json for matched cutouts")
    args = cli.parse_args()
    frozen = args.frozen_scores.read_bytes() if args.frozen_scores else None
    digest = sha256(args.gas_map)
    if digest!=json.loads(args.source_report.read_text())["inputs"]["r00_t00.npz"]:
        raise ValueError("Tracer differs from fixed source")
    beams = {m["configuration"]:covariance(m) for m in json.loads(BEAMS.read_text())["maps"]}
    with np.load(args.gas_map) as tracer:
        if float(tracer["distance_mpc"])!=DISTANCE_MPC:
            raise ValueError("Tracer distance changed")
        points = np.column_stack([tracer[k+"_arcsec"] for k in ("major","minor")])
        result = diagnostic(args.snapshot,points,tracer["hi_msun"],beams["r10_t00"]-beams["r00_t00"],
                            frozen_scores=json.loads(frozen) if frozen is not None else None,
                            baryon_snapshot=args.baryon_snapshot,cutout=args.cutout,
                            anchor_level=args.anchor_level,center=args.center,normal=args.normal,major=args.major,bulk=args.bulk,side=args.side)
    result.update(tracer_sha256=digest,source_report_sha256=sha256(args.source_report),
                  beam_metadata_sha256=sha256(BEAMS),inclination_deg=62.,distance_mpc=DISTANCE_MPC)
    if frozen is not None:
        from hashlib import sha256 as digest
        result["frozen_scores_sha256"] = digest(frozen).hexdigest()
    payload = json.dumps(result,allow_nan=False,indent=2)
    with args.output.open("x") as stream:
        stream.write(payload+"\n")


if __name__=="__main__":
    main()
