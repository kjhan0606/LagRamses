"""Build a common G973 zoom geometry with the calibrated z=99 transfer tables."""
from configparser import ConfigParser
import json
import math
from pathlib import Path
import re
import sys


def config(path):
    c = ConfigParser(interpolation=None)
    c.optionxform = str
    with Path(path).open() as f:
        c.read_file(f)
    return c


def prepare(key, norm):
    base = config("geometry.conf")
    ref = config("reference.conf")
    assert base["setup"]["levelmin_TF"] == "9"
    assert base["setup"]["boxlength"] == "25"
    for option in ("zstart", "levelmin", "periodic_TF", "kspace_TF", "use_2LPT", "use_LLA"):
        assert base["setup"][option] == ref["setup"][option]
    for section in ("cosmology", "output"):
        base[section] = dict(ref[section])
    for name in ("force_pnorm", "vfact_scale", "require_transfer_k_coverage", "baryons"):
        base["setup"][name] = ref["setup"][name]
    base["random"]["restart"] = "yes"
    assert base["random"]["seed[8]"] == "20261103"
    assert base["setup"].getboolean("baryons") == (key == "l")
    assert base["output"].getboolean("grafic_gas_only") == (key == "q")
    assert base["cosmology"].getfloat("Omega_m") == (.315 if key == "l" else .0493017)
    assert base["cosmology"].getfloat("Omega_b") == .0493017
    assert base["cosmology"]["transfer_file"] == "../transfer_z99.dat"
    assert base["output"]["filename"] == "../ics"
    expected = 2.1e-9 * .6736**4 * (.6736/.05)**(.965-1) / (4*math.pi)
    assert math.isclose(base["setup"].getfloat("force_pnorm"), expected, rel_tol=1e-12)
    assert base["setup"].getfloat("vfact_scale") == norm["factors"][key]["vfact_scale"]
    with open("work/music.conf", "x") as f:
        base.write(f)


def verify(key, norm):
    log = Path("work/music.conf_log.txt").read_text()
    expected = {"cosmology/pnorm": norm["force_pnorm"],
                "cosmology/vfact": norm["lcdm_velocity_factor" if key == "l" else "velocity_factor_km_s_per_Mpc_h"],
                "setup/shift_x": -56, "setup/shift_y": 91, "setup/shift_z": 34}
    report = {"branch": key}
    for label, target in expected.items():
        value = float(re.search(label + r"\s*=\s*([0-9.eE+-]+)", log)[1])
        report[label] = value
        assert math.isclose(value, target, rel_tol=1e-9), (label, value, target)
    for level in range(9, 13):
        count = log.count(f"Loading white noise from file 'wnoise_{level:04d}.bin'")
        assert count == (2 if key == "q" else 4), (level, count)
    fields = {"ic_deltab", "ic_refmap", "ic_pvar_00001"} | {"ic_velb"+a for a in "xyz"}
    if key == "l":
        fields.update(p+a for p in ("ic_velc", "ic_posc") for a in "xyz")
    for level in range(8, 13):
        folder = Path(f"ics/level_{level:03d}")
        assert {p.name for p in folder.glob("ic_*") if p.stat().st_size > 56} == fields
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    action, key = sys.argv[1:]
    assert key in {"q", "l"}
    {"prepare": prepare, "verify": verify}[action](key, json.loads(Path("normalization.json").read_text()))
