"""Transfer signed Newtonian halo forces onto one frozen baryon map."""
import argparse
import json
from pathlib import Path

import numpy as np

from rar_one_pair import compare, fingerprint, freeze


def grid(plan):
    r = np.asarray(plan["radii_kpc"], float)
    phi = np.asarray(plan["azimuths_rad"], float)
    if (phi.ndim!=1 or len(phi)<4 or
            not np.allclose(phi,np.arange(len(phi))*(2*np.pi/len(phi)),atol=1.e-13,rtol=0)):
        raise ValueError("Require a full uniform disc azimuth grid from zero")
    shifts = plan["azimuth_shifts"]
    if (not shifts or any(type(j) is not int or not 0<=j<len(phi) for j in shifts)
            or len(set(shifts))!=len(shifts)):
        raise ValueError("Missing, duplicate or out-of-range angular shift")
    if not 0 < plan["scale_factor"] < np.inf:
        raise ValueError("Invalid target epoch")
    return r,phi


def prepare(plan):
    """Bind the angular samples as well as the medians before loading controls."""
    r,phi = grid(plan)
    data = {key:value for key,value in plan.items()
            if key not in ("scale_factor","azimuths_rad","azimuth_shifts","donor_ids")}
    ids = plan["donor_ids"]
    if not ids or any(not isinstance(s,str) or not s.strip() for s in ids) or len(set(ids))!=len(ids):
        raise ValueError("Expected unique donor IDs")
    data["cases"] = {}
    for key,case in plan["cases"].items():
        if set(case)!={"baryon_m_s2","qumond_m_s2"}:
            raise ValueError("Target must contain only baryons and QUMOND")
        profiles = {}
        for model,values in case.items():
            acc = np.asarray(values,float)
            if acc.shape!=(len(r),len(phi)) or not np.isfinite(acc).all():
                raise ValueError("Invalid angular force map")
            profiles[model] = np.median(acc,axis=1).tolist()
        data["cases"][key] = profiles
    return data,dict(plan_sha256=fingerprint(plan),selection=freeze(data))


def halo_field(report, plan):
    r,phi = grid(plan)
    meta = report["source"]
    if (meta["dark_component"]!="cdm" or meta["wave"] is not None
            or not 0<meta["mass_msun"]["cdm"]<np.inf or not meta["snapshot"]):
        raise ValueError("Need a nonempty CDM donor")
    if not np.isclose(meta["scale_factor"],plan["scale_factor"],rtol=1.e-12,atol=0):
        raise ValueError("Wrong donor epoch")
    if not np.array_equal(report["radii_kpc"],r) or not np.array_equal(report["azimuths_rad"],phi):
        raise ValueError("Mismatched donor sampling")
    # Both vectors in the source report were sampled in its local disc frame.
    axes = np.asarray([report["disc_normal"],report["major"]],float)
    if axes.shape!=(2,3) or not np.allclose(axes@axes.T,np.eye(2),atol=1.e-10,rtol=0.):
        raise ValueError("Invalid donor frame")
    def force(name):
        field = report["fields"][name]
        a = np.asarray(field["inward_m_s2"],float)
        if a.shape!=(len(r),len(phi)) or not np.isfinite(a).all():
            raise ValueError("Invalid donor field")
        np.testing.assert_allclose(np.median(a,axis=1),field["median_m_s2"],rtol=1.e-12,atol=0.)
        return a
    # Newtonian linearity applies to each signed sample before any reduction.
    return force("halo")-force("baryon")


def transfer(plan, lock, donors):
    data,expected = prepare(plan)
    if lock!=expected or lock["selection"]["choice"] is None:
        raise ValueError("Changed plan or no frozen pair")
    if set(donors)!=set(plan["donor_ids"]):
        raise ValueError("Incomplete or unexpected donor family")
    models,records = {},{}
    for name in plan["donor_ids"]:
        donor = donors[name]
        field = halo_field(donor,plan)
        records[name] = dict(sha256=fingerprint(donor),source=donor["source"])
        for shift in plan["azimuth_shifts"]:
            rotated = np.roll(field,shift,axis=1)
            models[f"{name}@{shift}"] = {
                key:np.median(np.asarray(case["baryon_m_s2"])+rotated,axis=1).tolist()
                for key,case in plan["cases"].items()}
    family = dict(provenance="Frozen angular transfer of Newtonian CDM forces",
                  lock_sha256=fingerprint(lock["selection"]),models=models,donors=records)
    return dict(plan_sha256=lock["plan_sha256"], family=family,
                result=compare(data,lock["selection"],family),
                scope="Static force substitution. No relaxation or feedback response to the target disc.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("plan",type=Path)
    cli.add_argument("output",type=Path)
    cli.add_argument("--compare",type=Path,nargs=2,metavar=("LOCK","DONOR_MANIFEST"))
    args = cli.parse_args()
    plan = json.loads(args.plan.read_text())
    _,lock = prepare(plan)
    if args.compare:
        saved,manifest = args.compare
        if lock!=json.loads(saved.read_text()) or lock["selection"]["choice"] is None:
            raise ValueError("Changed plan or no frozen pair")
        profiles = {key:json.loads((manifest.parent/path).read_text())
                    for key,path in json.loads(manifest.read_text()).items()}
        result = transfer(plan,lock,profiles)
    else:
        result = lock
    text = json.dumps(result,allow_nan=False,indent=2)
    with args.output.open("x") as stream:
        stream.write(text+"\n")
