"""Prepare and check the matched baryon-only Group 434 GR diagnostic seed."""
import argparse
from configparser import ConfigParser
from contextlib import ExitStack
import json
import math
from pathlib import Path
import re
import struct

import numpy as np
from scipy.fft import rfftn
from scipy.integrate import quad

from lcdm_g434_music_replay import open_field, read_plane
from qumond_noise_replay import noise, prediction
from qumond_parent_spectra import correlations, lattice, spline


BOX = 25.
H = .6736
OMEGA_B = .0493017
ZSTART = 99
LEVELMIN, LEVELMAX = 8, 12
FIELDS = ("ic_deltab", "ic_velbx", "ic_velby", "ic_velbz")


def logged_value(path, name):
    matches = re.findall(rf"\bcosmology/{name}\s*=\s*(\S+)", path.read_text())
    if len(matches) != 1 or not math.isfinite(float(matches[0])):
        raise ValueError(f"expected one finite logged {name} in {path}")
    return float(matches[0])


def native_velocity_factor(a):
    """Replay lagMUSIC's FLRW CalcVFact for its baryon-only background."""
    def expansion(scale):
        return math.sqrt(OMEGA_B/scale**3 + 1.-OMEGA_B)

    e = expansion(a)
    growth = 2.5*e*quad(lambda scale: 1./(scale*expansion(scale))**3,
                        0., a, epsabs=0., epsrel=2e-12)[0]
    return 100.*(-1.5*OMEGA_B/(a*a*e) + 2.5/(a*growth*e))


def export_transfer(root, lcdm, transfer, levelmax=LEVELMAX):
    settings = json.loads((transfer/"settings.json").read_text())
    expected = {"redshift": ZSTART, "h": H, "omega_b": OMEGA_B, "omega_cdm": 0.,
                "transfer_fields": ["delta_baryon", "v_newtonian_baryon"]}
    if any(settings[key] != value for key, value in expected.items()):
        raise ValueError("unexpected cosmology or fields in the baryon transfer")
    with np.load(transfer/"samples.npz") as samples:
        if samples["redshift"].item() != ZSTART:
            raise ValueError("wrong epoch for transfer samples")
        k = np.asarray(samples["q_Mpc_inv"], dtype=float)/H
        baryon = np.asarray(samples["transfer"], dtype=float)
    kmin, corner = 2*np.pi/BOX, np.sqrt(3.)*np.pi*2**levelmax/BOX
    if (k.ndim != 1 or baryon.shape != (len(k), 2) or not np.isfinite(baryon).all()
            or not np.all(np.diff(k)>0.) or not 0.<k[0]<=kmin or not k[-1]>=corner):
        raise ValueError("signed transfer samples do not cover the nested Fourier modes")
    table = np.zeros((len(k), 13))
    table[:, 0] = k
    # The total matter density is the baryon density when Omega_cdm=0.
    # lagMUSIC reads the baryon velocity in column 12 and uses Omega_b/Omega_m.
    table[:, [2, 6, 7, 8]] = baryon[:, 0, None]
    table[:, [11, 12]] = baryon[:, 1, None]
    np.savetxt(root/"transfer_z99.dat", table, fmt="%.17e",
               header="k_h_Mpc, signed CAMB columns for one-fluid baryon-only GR seed")
    log = lcdm/"g434/music.conf_log.txt"
    pnorm = logged_value(log, "pnorm")
    a = 1./(1.+ZSTART)
    vfact = a*settings["H_km_s_Mpc"]/H
    raw_vfact = native_velocity_factor(a)
    if min(pnorm, vfact, raw_vfact) <= 0.:
        raise ValueError("nonpositive density or velocity normalization")
    metadata = dict(redshift=ZSTART, omega_m=OMEGA_B, omega_b=OMEGA_B, h=H,
                    force_pnorm=pnorm, nspec=logged_value(log, "nspec"),
                    lcdm_velocity_factor=logged_value(log, "vfact"),
                    velocity_factor_km_s_per_Mpc_h=vfact, native_velocity_factor=raw_vfact,
                    velocity_factor_scale=vfact/raw_vfact, min_k_h_Mpc=float(k[0]),
                    max_k_h_Mpc=float(k[-1]))
    metadata[f"level_{levelmax}_corner_h_Mpc"] = float(corner)
    (root/"normalization.json").write_text(json.dumps(metadata, indent=2, allow_nan=False)+"\n")

    return metadata


def prepare(root, lcdm, transfer):
    metadata = export_transfer(root, lcdm, transfer)
    pnorm = metadata["force_pnorm"]
    velocity_scale = metadata["velocity_factor_scale"]
    for name, last in (("unigrid", LEVELMIN), ("zoom", LEVELMAX)):
        config = ConfigParser(interpolation=None)
        config.optionxform = str
        with (lcdm/"g434/music.conf").open() as stream:
            config.read_file(stream)
        if (config["setup"].getint("zstart") != ZSTART
                or config["setup"].getfloat("boxlength") != BOX
                or not config["random"].getboolean("restart")):
            raise ValueError("unregistered reference IC contract")
        config["setup"].update(levelmax=str(last), baryons="no", use_2LPT="no",
                               force_pnorm=f"{pnorm:.15e}", vfact_scale=f"{velocity_scale:.15e}",
                               require_transfer_k_coverage="yes")
        config["cosmology"].update(Omega_m=str(OMEGA_B), Omega_L=str(1.-OMEGA_B),
                                   transfer_file="../../transfer_z99.dat")
        config["output"]["grafic_gas_only"] = "yes"
        work = root/name/"g434"
        work.mkdir(parents=True)
        with (work/"music.conf").open("x") as stream:
            config.write(stream)
        (work/"points.txt").symlink_to(lcdm/"g434/points.txt")
        for lev in range(LEVELMIN,last+1):
            filename = f"wnoise_{lev:04d}.bin"
            (work/filename).symlink_to(lcdm/"g434"/filename)


def check_run(root, name, last, metadata):
    location = root/name/"g434"
    path = location/"music.conf_log.txt"
    log = path.read_text()
    for quantity, expected, tolerance in (("pnorm",metadata["force_pnorm"],6e-12),
            ("vfact",metadata["velocity_factor_km_s_per_Mpc_h"],1e-9)):
        # MUSIC uses GSL for the growth quadrature. The independent SciPy
        # estimate of its velocity factor need not round to the same digits.
        actual = logged_value(path,quantity)
        if not math.isclose(actual,expected,rel_tol=tolerance):
            raise ValueError(f"incorrect {quantity} in {name}: {actual} vs {expected}")
    if ("Input transfer table covers the nonzero Fourier modes" not in log
            or re.search(r"Storing white noise field|Generating random numbers", log)):
        raise ValueError(f"missing coverage check or regenerated white noise in {name}")
    for lev in range(LEVELMIN,last+1):
        if log.count(f"Loading white noise from file 'wnoise_{lev:04d}.bin'") != 2:
            raise ValueError(f"expected density and velocity cache reads at level {lev}")


def check_header(path, header, level):
    numbers = struct.unpack("<3i9f",header)
    np.testing.assert_allclose(numbers[3],BOX/H/2**level,rtol=2e-7)
    np.testing.assert_allclose(numbers[7:],[1./(1.+ZSTART),OMEGA_B,1.-OMEGA_B,100*H,OMEGA_B],rtol=2e-7)


def unigrid(root):
    metadata = json.loads((root/"normalization.json").read_text())
    check_run(root, "unigrid", LEVELMIN, metadata)
    n = 2**LEVELMIN
    mask, wave, k, weights = lattice(n,BOX)
    white = noise(root/"unigrid/g434/wnoise_0008.bin",mask,n)
    table = np.loadtxt(root/"transfer_z99.dat")
    field = root/"unigrid/ics/level_008"
    if set(p.name for p in field.iterdir()) != set(FIELDS):
        raise ValueError("unexpected unigrid field list")
    result = {}
    for name, expected in prediction(white,k,wave,spline(table,2,k),spline(table,11,k),
                                     metadata["force_pnorm"],metadata["nspec"],
                                     metadata["velocity_factor_km_s_per_Mpc_h"],BOX):
        with ExitStack() as stack:
            stream, header, shape = open_field(stack, field/name)
            check_header(field/name, header, LEVELMIN)
            if shape != (n,)*3:
                raise ValueError("invalid parent dimensions")
            cube = np.empty(shape)
            for plane in cube:
                plane[:] = read_plane(stream,n*n,field/name).reshape(n,n)
        actual = rfftn(cube,workers=1)[mask]/n**3
        compare = correlations(actual,expected,weights)
        if compare["residual_over_second_rms"] > 3e-6:
            raise ValueError(f"absolute amplitude or signed phase disagreement for {name}: {compare}")
        result[name] = compare
    print(json.dumps(result, indent=2, allow_nan=False))


def zoom(root, lcdm):
    metadata = json.loads((root/"normalization.json").read_text())
    check_run(root, "zoom", LEVELMAX, metadata)
    location = root/"zoom"
    reference = lcdm/"ics"
    target = location/"ics"
    config = ConfigParser(interpolation=None)
    with (location/"g434/music.conf").open() as stream:
        config.read_file(stream)
    scale = np.float32(config["output"].getfloat("ramses_pvar_val", fallback=1.))
    pvar = None
    if scale > 0.:
        slot = config["output"].getint("ramses_pvar_idx", fallback=1)
        pvar = f"ic_pvar_{slot:05d}"
    expected_files = {*FIELDS,"ic_refmap"}
    if pvar is not None:
        expected_files.add(pvar)
    def shift(path):
        return re.findall(r"Domain will be shifted by \([^)]+\)",path.read_text())
    if len(shift(location/"music.log")) != 1 or shift(location/"music.log") != shift(lcdm/"music.log"):
        raise ValueError("different Group 434 box registration")
    report = {}
    for lev in range(LEVELMIN,LEVELMAX+1):
        relative = f"level_{lev:03d}"
        folder = target/relative
        if set(p.name for p in folder.iterdir()) != expected_files:
            raise ValueError(f"unexpected zoom field list at level {lev}")
        with ExitStack() as stack:
            old, registered, dims = open_field(stack, reference/relative/"ic_refmap")
            mask, header, shape = open_field(stack, folder/"ic_refmap")
            check_header(folder/"ic_refmap", header, lev)
            if registered[:32] != header[:32] or shape != dims:
                raise ValueError(f"geometry changed at level {lev}")
            passive = None
            if pvar is not None:
                passive, passive_header, _ = open_field(stack, folder/pvar)
                if passive_header != header:
                    raise ValueError(f"passive scalar header changed at level {lev}")
            fields = []
            for name in FIELDS:
                data, test_header, _ = open_field(stack, folder/name)
                if test_header != header:
                    raise ValueError(f"field header mismatch for {name}")
                fields.append(data)
            low = np.full(len(FIELDS),np.inf)
            high = -low
            marked = 0
            nx, ny, nz = dims
            for _ in range(nz):
                region = read_plane(mask,nx*ny,folder/"ic_refmap")
                if not np.array_equal(region,read_plane(old,nx*ny,reference/relative/"ic_refmap")):
                    raise ValueError(f"refinement mask changed at level {lev}")
                if passive is not None and not np.array_equal(
                        read_plane(passive,nx*ny,folder/pvar),region*scale):
                    raise ValueError(f"passive scalar differs from the refinement mask at level {lev}")
                marked += int(np.count_nonzero(region))
                for i, (data, name) in enumerate(zip(fields,FIELDS,strict=True)):
                    plane = read_plane(data,nx*ny,folder/name)
                    low[i] = min(low[i],float(plane.min()))
                    high[i] = max(high[i],float(plane.max()))
            if low[0] <= -1.:
                raise ValueError(f"nonpositive raw gas density at level {lev}")
            report[relative] = dict(shape=dims, marked_cells=marked,
                                    minimum=dict(zip(FIELDS,low.tolist())),
                                    maximum=dict(zip(FIELDS,high.tolist())))
    print(json.dumps(dict(domain_shift=shift(location/"music.log")[0],levels=report,
                          generated_passive_scalar=pvar,
                          passive_scalar_mask_factor=float(scale) if pvar is not None else None),
                     indent=2,allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("prepare","unigrid","zoom"))
    parser.add_argument("root",type=Path)
    parser.add_argument("--lcdm",type=Path)
    parser.add_argument("--transfer",type=Path)
    args = parser.parse_args()
    if args.operation == "prepare":
        prepare(args.root,args.lcdm.resolve(),args.transfer)
    elif args.operation == "unigrid":
        unigrid(args.root)
    else:
        zoom(args.root,args.lcdm)
