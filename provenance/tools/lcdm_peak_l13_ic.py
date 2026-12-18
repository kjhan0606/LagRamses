"""Construct a co-spatial LCDM control of the independent QUMOND peak at z=99."""
from configparser import ConfigParser
from contextlib import ExitStack
import json
from pathlib import Path
import re
import struct
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator

from lcdm_g434_music_replay import open_field, read_plane


def prepare(q, lcdm):
    meta = json.loads(Path("settings.json").read_text())
    original = json.loads((lcdm / "200/settings.json").read_text())
    for key in ("redshift", "cosmology", "sampling_per_log", "accuracy", "camb_version"):
        if meta[key] != original[key]:
            raise ValueError(f"LCDM transfer settings changed for {key}")
    norm = json.loads((q / "normalization.json").read_text())
    corner = np.sqrt(3) * np.pi * 8192 / 25
    if meta["last_k_h_Mpc"] < corner or meta["first_k_h_Mpc"] > 2*np.pi/25:
        raise ValueError("Incomplete LCDM k coverage")
    np.testing.assert_allclose(meta["sigma8_z0"], original["sigma8_z0"], rtol=1e-4)
    old = np.loadtxt(lcdm / "200/transfer_z99.dat")
    new = np.loadtxt("transfer_z99.dat")
    # Changing kmax shifts CAMB's logarithmic sampling. Interpolate signed
    # transfer amplitudes in log k only for this diagnostic, never for MUSIC.
    for table in (old, new):
        if table.shape[1] != 13 or not np.isfinite(table).all() or np.any(np.diff(table[:,0]) <= 0):
            raise ValueError("Malformed transfer table")
    k = old[:, 0]
    if k.min() < new[0,0] or k.max() > new[-1,0]:
        raise ValueError("Extended transfer does not span the original table")
    sampled = PchipInterpolator(np.log(new[:,0]), new[:,1:], extrapolate=False)(np.log(k))
    differences = {}
    for col, name in [(1, "cdm"), (2, "baryon"), (10, "vcdm"), (11, "vbaryon")]:
        differences[name] = {}
        for label, mask in [("all", k>0), ("box", k>=2*np.pi/25), ("fine", k>=100)]:
            ref = old[mask, col]
            differences[name][label] = float(np.linalg.norm(ref-sampled[mask,col-1])/np.linalg.norm(ref))
    Path("transfer_check.json").write_text(json.dumps(dict(
        corner_h_Mpc=corner, overlap_nodes=len(k), identical_nodes=len(np.intersect1d(k,new[:,0])),
        relative_l2=differences), indent=2, allow_nan=False)+"\n")
    config = ConfigParser(interpolation=None)
    config.optionxform = str
    config.read(q / "zoom/g434/music.conf")
    old_config = ConfigParser(interpolation=None)
    old_config.optionxform = str
    old_config.read(lcdm / "g434/music.conf")
    config["cosmology"] = dict(old_config["cosmology"])
    config["cosmology"]["transfer_file"] = "../../transfer_z99.dat"
    config["setup"]["baryons"] = "yes"
    del config["setup"]["vfact_scale"]
    np.testing.assert_equal(float(config["setup"]["force_pnorm"]), norm["force_pnorm"])
    config["output"]["grafic_gas_only"] = "no"
    with Path("zoom/g434/music.conf").open("x") as stream:
        config.write(stream)


def verify(q):
    norm = json.loads((q / "normalization.json").read_text())
    reg = json.loads((q / "registration.json").read_text())
    log = Path("zoom/g434/music.conf_log.txt").read_text()
    if "Input transfer table covers the nonzero Fourier modes" not in log:
        raise ValueError("Missing MUSIC transfer coverage receipt")
    for key, ref in [("pnorm", "force_pnorm"), ("vfact", "lcdm_velocity_factor")]:
        value, = re.findall(rf"\bcosmology/{key}\s*=\s*(\S+)", log)
        np.testing.assert_allclose(float(value), norm[ref], rtol=1e-9, atol=0)
    report = {}
    for level in range(8, 14):
        folder = Path(f"zoom/ics/level_{level:03d}")
        fields = ["ic_refmap", "ic_deltab"] + ["ic_"+stem+axis for stem in ("velb", "velc", "posc") for axis in "xyz"]
        results = {}
        for field in fields:
            with ExitStack() as stack:
                path = folder / field
                stream, header, shape = open_field(stack, path)
                info = struct.unpack("<3i9f", header)
                np.testing.assert_allclose(info[7:], [.01, .315, .685, 67.36, .0493017], rtol=2e-6, atol=0)
                other = q / folder / "ic_refmap"
                reference, refheader, refshape = open_field(stack, other)
                if shape != refshape or header[:32] != refheader[:32]:
                    raise ValueError(f"Geometry mismatch {level}/{field}")
                lo, hi, marked = np.inf, -np.inf, 0
                for _ in range(shape[2]):
                    plane = read_plane(stream, shape[0]*shape[1], path)
                    if field == "ic_refmap":
                        np.testing.assert_array_equal(plane, read_plane(reference, plane.size, other))
                        marked += int(np.count_nonzero(plane))
                    lo, hi = min(lo, float(plane.min())), max(hi, float(plane.max()))
                if field == "ic_refmap":
                    np.testing.assert_equal(marked, reg["levels"][str(level)]["marked_cells"])
                    results["marked_cells"] = marked
                elif lo == hi or (field == "ic_deltab" and lo <= -1):
                    raise ValueError(f"Invalid LCDM field {path}")
                results[field] = [lo, hi]
        report[level] = results
    Path("matched.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        verify(Path(sys.argv[2]))
