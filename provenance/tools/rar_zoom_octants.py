"""Compare full and azimuthally averaged CDM forces on the same simulated disc."""
import argparse
import json
from pathlib import Path

import numpy as np

from rar_zoom_halo_transfer import halo_field, fingerprint
from ramses_snapshot_units import M_PER_KPC


def bend(r, inclination, force):
    if not np.isfinite(force).all() or force.shape != (3,8):
        raise ValueError("Expected three complete octants")
    if np.any(force<=0):
        return dict(status="nonpositive", indices=np.argwhere(force<=0).tolist())
    c = np.array([1.,2**-.5,0.,-2**-.5,-1.,-2**-.5,0.,2**-.5])
    los = np.sin(np.deg2rad(inclination))*c*np.sqrt(r[:,None]*M_PER_KPC*force)/1000
    return velocity_bend(r,los)


def velocity_bend(r,los):
    if los.shape!=(3,8) or not np.isfinite(los).all():
        raise ValueError("Expected 24 finite point velocities")
    values = np.mean(los*(-1.)**np.arange(8),axis=1)
    w = np.log(r[1]/r[0])/np.log(r[2]/r[0])
    return dict(status="ok", alternating_kms=values.tolist(),
                bend_kms=float(values[1]-(1-w)*values[0]-w*values[2]))


def gas_comparison(r, inclination, velocity, radial, normal, gravity, cells, centre):
    """Midplane peculiar velocities relative to a supplied Cartesian bulk motion."""
    if (r.shape!=(3,) or not np.all(np.diff(r)>0) or not np.all(r>0)
            or velocity.shape!=(3,8,3) or radial.shape!=(8,3) or cells.shape!=(3,8,2)
            or not 0<inclination<90):
        raise ValueError("Invalid gas octant samples")
    phi = np.arange(8)*np.pi/4
    inc = np.deg2rad(inclination)
    components = dict(
        radial=(velocity*radial).sum(axis=-1)*np.sin(inc)*np.sin(phi),
        tangential=(velocity*np.cross(normal,radial)).sum(axis=-1)*np.sin(inc)*np.cos(phi),
        vertical=(velocity@normal)*np.cos(inc))
    los = sum(components.values())
    direct = velocity@(radial[2]*np.sin(inc)+normal*np.cos(inc))
    np.testing.assert_allclose(los,direct,atol=1e-10,rtol=1e-12)
    components["total"] = los
    gas = {key:velocity_bend(r,u) for key,u in components.items()}
    force = bend(r,inclination,gravity)
    count = len(np.unique(cells.reshape(-1,2),axis=0))
    hits = int(np.all(cells==centre,axis=2).sum())
    supported = count==24 and hits==0
    shift = None
    if supported and force["status"]=="ok":
        shift = gas["total"]["bend_kms"]-force["bend_kms"]
    return dict(distinct_leaves=count,centre_hits=hits,distinct_from_each_other_and_centre=supported,
                native_gravity=force,gas=gas,gas_los_kms=los.tolist(),gas_minus_native_kms=shift)


def compare(report, inclination, indices):
    r = np.asarray(report["radii_kpc"],float)
    phi = np.asarray(report["azimuths_rad"],float)
    if (not 0<inclination<90 or len(phi)%8 or len(indices)!=3 or
            any(type(i) is not int or not 0<=i<len(r) for i in indices)
            or r.ndim!=1 or not np.isfinite(r).all() or r[0]<=0 or
            np.any(np.diff(r)<=0) or np.any(np.diff(indices)<=0)):
        raise ValueError("Invalid zoom triplet, inclination or angular sampling")
    plan = dict(radii_kpc=r,azimuths_rad=phi,scale_factor=report["source"]["scale_factor"],
                azimuth_shifts=[0])
    dm = halo_field(report,plan)
    b,q = (np.asarray(report["fields"][k]["inward_m_s2"],float) for k in ("baryon","qumond"))
    if q.shape!=b.shape or not np.isfinite(q).all():
        raise ValueError("Invalid QUMOND field")
    x,z = map(np.asarray,(report["major"],report["disc_normal"]))
    radial = np.cos(phi[:,None])*x+np.sin(phi[:,None])*np.cross(z,x)
    fields = dict(baryon=b,qumond=q,halo=b+dm)
    results = {}
    for frame in ("relative","box"):
        if frame=="box":
            # Relative inward = box inward + a(centre) dot e_R.
            for key in fields:
                centre = np.asarray(report["centre_acceleration_m_s2"][key],float)
                if centre.shape!=(3,) or not np.isfinite(centre).all():
                    raise ValueError("Invalid centre acceleration")
                fields[key] = fields[key]-radial@centre
        dark = fields["halo"]-fields["baryon"]
        mean = dark.mean(axis=1,keepdims=True)
        models = dict(qumond=fields["qumond"],full=fields["halo"],
                      mean=fields["baryon"]+mean)
        row = {key:bend(r[indices],inclination,field[indices,::len(phi)//8])
               for key,field in models.items()}
        for key,a,c in (("q_minus_full","qumond","full"),("q_minus_mean","qumond","mean"),
                        ("angular_shift","full","mean")):
            row[key+"_kms"] = (row[a]["bend_kms"]-row[c]["bend_kms"]
                               if row[a]["status"]==row[c]["status"]=="ok" else None)
        row["mean_dm_m_s2"] = mean[indices,0].tolist()
        results[frame] = row
    return dict(report_sha256=fingerprint(report),inclination_deg=inclination,
                radii_kpc=r[indices].tolist(),frames=results)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("report",type=Path)
    cli.add_argument("output",type=Path)
    cli.add_argument("--inclination",type=float,required=True)
    cli.add_argument("--indices",type=int,nargs=3,required=True)
    args = cli.parse_args()
    result = compare(json.loads(args.report.read_text()),args.inclination,args.indices)
    with args.output.open("x") as stream:
        json.dump(result,stream,allow_nan=False,indent=2)
