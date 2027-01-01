"""Reconstruct tagged gas kinematics from the archived G451 ring tables."""
import hashlib
import json
import math
from pathlib import Path

BASE = Path(__file__).resolve().parent
KPC = 3.0856775814913673e19
RADII = [1., 2., 4., 8.]
PAIRS = {"extend": 1899844, "step621": 1890162, "z39": 1923299}


def read(path):
    return json.loads(path.read_text())


def check(a, b):
    if not math.isclose(a, b, rel_tol=3.e-10, abs_tol=1.e-25):
        raise ValueError((a, b))


def extract(stage, model, previous, age):
    job = PAIRS[stage]
    parent = BASE.parent / f"g451_pair_update_{job}"
    info = {}
    for line in (BASE/f"{job}_{model}.info").read_text().splitlines():
        key, val = line.split("=")
        info[key.strip()] = float(val)
    a = info["aexp"]
    matter = info["omega_m"]/a**3
    vacuum = info["omega_l"]
    hubble = info["H0"]*math.sqrt(matter + vacuum + info["omega_k"]/a**2)/1000
    # For an inward positive sign the homogeneous contribution is -a'' R / a.
    g0 = info["H0"]**2 * (0.5*matter-vacuum)/KPC
    report = read(parent/"report.json")
    measured = read(parent/"measurements.json")
    state = report["models"][model]
    check(a, state["aexp"])
    check(1/a-1, report["z"])
    check(hubble, measured["spheres"][model]["H_kms_per_kpc"])
    assert report["stage"] == stage and state["active_stars"] == state["births"] == 0
    frames = measured["centre_rings"][model]
    profile = frames["profiles"][frames["selections"]["tag"]]
    assert profile["xyz_box"] == state["peaks"]["tag"]["xyz_box"]
    records = []
    for source in profile["rings"]:
        r = source["r_kpc"]
        if r not in RADII:
            continue
        assert not source["centre_hits"] and r >= 2*source["max_cell_kpc"]
        hr = hubble*r
        peculiar = source["inward_m_s2"]
        inward = peculiar + g0*r
        vr = hr + source["vr_kms"]
        speed = abs(source["vphi_kms"])
        if age is not None:
            check(age["elapsed_myr"], state["Myr_since_z99"])
            check(age["aexp"], a)
            assert age["tagged_peak_box"] == profile["xyz_box"]
            row = age["rings"][str(float(r))]
            check(speed, row["abs_vphi_kms"])
            check(vr/hr, row["radial_mean_over_HR"])
        if previous:
            old = previous["rings"][len(records)]
            check(r, old["radius_proper_kpc"])
            check(inward, old["relative_gravity_inward_m_s2"])
            check(inward*KPC/(r*(1000*hubble)**2), old["relative_gravity_inward_over_H2R"])
        required = math.sqrt(r*KPC*inward)/1000 if inward > 0 else None
        records.append(dict(radius_kpc=r, HR_kms=hr, radial_proper_kms=vr, radial_over_HR=vr/hr,
                            abs_azimuthal_kms=speed, peculiar_inward_m_s2=peculiar,
                            background_inward_m_s2=g0*r, relative_inward_m_s2=inward,
                            relative_over_H2R=inward*r*KPC/(1000*hr)**2,
                            balance_kms=required, azimuthal_over_balance=speed/required if required else None))
    assert [d["radius_kpc"] for d in records] == RADII
    return dict(model=model, z=report["z"], elapsed_myr=state["Myr_since_z99"], rings=records)


if __name__ == "__main__":
    src = BASE/"comparison.json"
    assert hashlib.sha256(src.read_bytes()).hexdigest() == "c26fba76a4349f813a4564e1d9a8d81e074094acb2b51cb21f4b854d98320238"
    samples = read(src)["samples"]
    old = read(BASE.parent/"g451_background_acceleration_20270101"/"relative_gravity.json")["runs"]
    result = {}
    for name, stage, model, key in [
            ("lcdm_z48.982", "step621", "l", None), ("qumond_z48.982", "step621", "q", "q_later"),
            ("lcdm_z39", "z39", "l", "lcdm"), ("qumond_z39", "z39", "q", "q_same_z"),
            ("qumond_z58.832", "extend", "q", "q_earlier")]:
        result[name] = extract(stage, model, old.get(name), samples.get(key))
    for name, values in {"lcdm_z48.982": (106.87, 95.61, 87.20),
                         "qumond_z48.982": (42.28, 42.55, 29.10),
                         "qumond_z39": (30.27, 30.59, 20.56)}.items():
        row = result[name]["rings"][-1]
        for field, value in zip(("HR_kms", "radial_proper_kms", "balance_kms"), values, strict=True):
            assert abs(row[field]-value) <= .005, (name, field, value, row[field])
    print(json.dumps(result, indent=2, allow_nan=False))
