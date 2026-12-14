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
from ramses_snapshot_units import physical_units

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


def sample(snapshot, xy, center, normal, major, side, bulk):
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
        _, velocity, _, gamma = read_gas(h,levels[1:],rows[1:],take_cells)
    from ramses_snapshot_units import M_PER_KPC
    unit = units.box_kpc*M_PER_KPC/units.time_seconds/1000
    gas = (velocity*unit-bulk)@los
    # -r dot (g-g0) in squared physical velocity units.
    squared = -np.sum((force[1:]-force[0])*displacement,axis=1)*unit**2/units.box_kpc
    same = (levels[1:]==levels[0]) & (rows[1:]==rows[0])
    circular = np.full_like(gas,np.nan)
    ok = (squared>0)&(radius>0)&~same
    circular[ok] = np.sqrt(squared[ok])*np.sin(INC)*xy[ok,0]*KPC_PER_ARCSEC/radius[ok]
    if not np.isfinite(gas).all():
        raise ValueError("Invalid gas velocities")
    return dict(gas=gas,circular=circular), dict(scale_factor=a,unit_source=units.source,
        gamma=gamma,velocity_unit_kms=unit,los=los.tolist(),center_leaf_samples=int(same.sum()),
        maximum_leaf_kpc=float(units.box_kpc/np.exp2(levels[1:]).min()))


def diagnostic(snapshot, points, flux, cov, **geometry):
    if points.shape!=(len(flux),2) or flux.ndim!=1 or not np.isfinite(points).all() or not np.any(flux>0):
        raise ValueError("Invalid tracer sample")
    targets = apertures()
    weights, coverage = beam_weights(points,flux,targets,cov)
    fields, info = sample(snapshot,np.vstack([points,targets.reshape(-1,2)]),**geometry)
    shape = targets.shape[:-1]
    curves = {}
    for name, vector in fields.items():
        source, intrinsic = vector[:len(points)], vector[len(points):]
        missing = ~np.isfinite(source)
        projected = weights@np.where(missing,0.,source)
        lost = weights@missing.astype(float)
        projected[~coverage | (lost>0)] = np.nan
        info[name+"_missing_apertures"] = int(np.count_nonzero(~np.isfinite(projected)))
        info[name+"_max_unsupported_light_fraction"] = float(lost.max()) if coverage.any() else None
        for mode, values in (("direct",intrinsic),("beam",projected)):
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
        rows.append(row)
    return dict(snapshot=str(snapshot.resolve()), geometry=geometry, sampling=info, triplets=rows)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("snapshot","gas_map","source_report","output"):
        cli.add_argument(key,type=Path)
    for key in ("center","normal","major","bulk"):
        cli.add_argument("--"+key,nargs=3,type=float,required=True)
    cli.add_argument("--side",type=int,choices=(-1,1),required=True)
    args = cli.parse_args()
    digest = sha256(args.gas_map)
    if digest!=json.loads(args.source_report.read_text())["inputs"]["r00_t00.npz"]:
        raise ValueError("Tracer differs from fixed source")
    beams = {m["configuration"]:covariance(m) for m in json.loads(BEAMS.read_text())["maps"]}
    with np.load(args.gas_map) as tracer:
        if float(tracer["distance_mpc"])!=DISTANCE_MPC:
            raise ValueError("Tracer distance changed")
        points = np.column_stack([tracer[k+"_arcsec"] for k in ("major","minor")])
        result = diagnostic(args.snapshot,points,tracer["hi_msun"],beams["r10_t00"]-beams["r00_t00"],
                            center=args.center,normal=args.normal,major=args.major,bulk=args.bulk,side=args.side)
    result.update(tracer_sha256=digest,source_report_sha256=sha256(args.source_report),
                  beam_metadata_sha256=sha256(BEAMS),inclination_deg=62.,distance_mpc=DISTANCE_MPC)
    payload = json.dumps(result,allow_nan=False,indent=2)
    with args.output.open("x") as stream:
        stream.write(payload+"\n")


if __name__=="__main__":
    main()
