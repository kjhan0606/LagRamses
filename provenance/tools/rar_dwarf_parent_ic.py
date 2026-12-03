"""Stage the uniform dwarf-search parent and measure shared Fourier modes."""
import argparse
from configparser import ConfigParser
from contextlib import ExitStack
from hashlib import sha256
import json
from pathlib import Path
import shutil
import struct

import numpy as np
from scipy.fft import rfftn
from scipy.interpolate import CubicSpline

from lcdm_g434_music_replay import open_field, read_plane


REFERENCE = Path("/gpfs/kjhan/RAR_QUMOND/initial_conditions/dmo_parent_z49_n256_1269226")
TABLE_SHA = "96d94a9ba8b69f102511435032698bdc53199f15b3d6d89012e7ce9224d28493"
CONFIG_SHA = "a1daaaa0922e71fd352647c70f2b96bc133cf468c1c0f267739f2802332255ae"
DENSE_SHA = "2382c3c8a00d8302f06e23db2b108f3218bfd8d8dda2fb61c4d355621e0c3e8f"
FIELDS = ["ic_deltab", *("ic_posc" + s for s in "xyz"), *("ic_velc" + s for s in "xyz")]
BANDS = ["through_n_over_8", "through_n_over_4", "remaining_interior_cube"]


def verify_small_input(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Input checksum mismatch for {path}")


def write_report(path, report):
    with path.open("x") as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write("\n")


def total_transfers(path, baryon_fraction):
    table = np.loadtxt(path)
    if table.shape[1] != 13 or not np.isfinite(table).all() or np.any(np.diff(table[:, 0]) <= 0):
        raise ValueError(f"Invalid CAMB table {path}")
    velocity = (1 - baryon_fraction) * table[:, 10] + baryon_fraction * table[:, 11]
    return table[:, 0], (table[:, 6], velocity)


def stage(root, dense):
    original = REFERENCE / "effective.conf"
    transfer = REFERENCE / "transfer.dat"
    verify_small_input(original, CONFIG_SHA)
    verify_small_input(transfer, TABLE_SHA)
    verify_small_input(dense, DENSE_SHA)
    config = ConfigParser(interpolation=None)
    config.optionxform = str
    config.read(original)
    setup, cosmology = config["setup"], config["cosmology"]
    fraction = float(cosmology["Omega_b"]) / float(cosmology["Omega_m"])
    k, parent_fields = total_transfers(transfer, fraction)
    dense_k, dense_fields = total_transfers(dense, fraction)
    fundamental = 2 * np.pi / float(setup["boxlength"])
    corner = np.sqrt(3) * 256 * fundamental
    if not (max(k[0], dense_k[0]) <= fundamental < corner <= min(k[-1], dense_k[-1])):
        raise ValueError("CAMB tables do not cover the fine grid")
    # Compare between the sparse nodes as well as at both mesh limits.
    sample = np.unique(np.r_[fundamental, dense_k[(dense_k > fundamental) & (dense_k < corner)], corner])
    errors = {}
    for name, field, dense_field in zip(("density", "velocity"), parent_fields, dense_fields):
        values = []
        for nodes, column in ((k, field), (dense_k, dense_field)):
            if np.min(column) <= 0:
                raise ValueError("Expected positive total-matter transfers in both registered tables")
            spline = CubicSpline(np.log10(nodes), np.log10(column), bc_type="natural", extrapolate=False)
            values.append(10 ** spline(np.log10(sample)))
        errors[name] = float(np.max(np.abs(values[0] / values[1] - 1)))
    if max(errors.values()) > 0.01:
        raise ValueError(f"Total transfer amplitude differs by more than 1%: {errors}")
    for key in ("levelmin", "levelmin_TF", "levelmax"):
        setup[key] = "9"
    setup["slab_rng"] = "no"
    config["random"].update({"seed[9]": "20261104", "kaveraging": "yes"})
    target = root.resolve()
    cosmology["transfer_file"] = str(target / "transfer.dat")
    config["output"]["filename"] = str(target / "ics")
    with (root / "effective.conf").open("x") as stream:
        config.write(stream)
    with transfer.open("rb") as src, (root / "transfer.dat").open("xb") as dst:
        shutil.copyfileobj(src, dst)
    write_report(root / "inputs.json", dict(
        original_config_sha256=CONFIG_SHA, transfer_sha256=TABLE_SHA, dense_table_sha256=DENSE_SHA,
        fundamental_h_mpc=fundamental, diagonal_nyquist_h_mpc=corner, table_max_h_mpc=float(k[-1]),
        comparison_samples=len(sample), max_fractional_transfer_difference=errors,
        equal_volume_particle_mass_ratio=0.125, expected_grafic_bytes=7*(56+512*(8+4*512**2)),
        expected_white_noise_bytes=12+8*512**3, effective_config=str(target / "effective.conf"),
    ))


def field_spectrum(root, level, name, workers):
    n = 2**level
    if name == "white_noise":
        path = root / "work" / f"wnoise_{level:04}.bin"
        with path.open("rb") as stream:
            if struct.unpack("<3I", stream.read(12)) != (n, n, n) or path.stat().st_size != 12+8*n**3:
                raise ValueError(f"Invalid noise header or size in {path}")
        grid = np.memmap(path, dtype="<f8", mode="r", offset=12, shape=(n, n, n))
        norm = "ortho"
    else:
        path = root / "ics" / f"level_{level:03}" / name
        with ExitStack() as stack:
            stream, header, shape = open_field(stack, path)
            expected = (25 / .6736 / n, 0, 0, 0, .02, .315, .685, 67.36, .0493017)
            scalars = struct.unpack("<3i9f", header)[3:]
            if shape != (n,)*3 or not np.allclose(scalars, expected, rtol=2e-7, atol=0):
                raise ValueError(f"Unexpected cosmology, spacing, offsets or dimensions in {path}")
            grid = np.empty((n, n, n), np.float64)
            for z in range(n):
                grid[z] = read_plane(stream, n*n, path).reshape(n, n)
        # On disk the array axes are z,y,x. The registration phase uses their sum.
        norm = "forward"
    extrema = [float(grid.min()), float(grid.max())]
    if not np.isfinite(extrema).all():
        raise ValueError(f"Nonfinite samples in {path}")
    return rfftn(grid, workers=workers, norm=norm), extrema


def shared_modes(coarse, fine):
    n = coarse.shape[0]
    if coarse.shape != (n, n, n//2+1) or fine.shape != (2*n, 2*n, n+1):
        raise ValueError("Expected two cubic real spectra with a twofold change in resolution")
    m = np.arange(1-n//2, n//2)
    z = np.arange(n//2)
    yz = m[:, None] + z
    yz_sq = m[:, None]**2 + z**2
    weights = np.broadcast_to(np.where(z == 0, 1, 2), yz.shape)
    totals = np.zeros((5, 3))
    for x in m:
        radius_sq = x*x + yz_sq
        band = np.searchsorted([(n/8)**2, (n/4)**2], radius_sq)
        valid = radius_sq > 0
        w = weights[valid]
        index = band[valid]
        # The centres differ by minus one quarter of a coarse cell along each axis.
        phase = np.exp((-0.5j*np.pi/n) * (x+yz))
        ref = (coarse[x % n, m % n, :n//2] * phase)[valid]
        new = fine[x % (2*n), m % (2*n), :n//2][valid]
        for row, value in enumerate((w, w*abs(ref)**2, w*abs(new)**2,
                                     w*(ref.conj()*new).real, w*abs(new-ref)**2)):
            totals[row] += np.bincount(index, weights=value, minlength=3)
    report = {}
    for label, (count, ref, new, cross, residual) in zip(BANDS, totals.T):
        if min(count, ref, new) <= 0:
            raise ValueError(f"Missing power or modes in {label}")
        report[label] = dict(full_mode_count=int(count), coherence=float(cross/np.sqrt(ref*new)),
                             power_ratio=float(new/ref), relative_l2=float(np.sqrt(residual/ref)))
    if int(totals[0].sum()) != (n-1)**3-1:
        raise ValueError("Incomplete inherited Fourier cube")
    return report


def new_band_power(fine):
    nf = fine.shape[0]
    old_nyquist = nf//4
    axes = np.minimum(np.arange(nf), nf - np.arange(nf))
    z = np.arange(nf//2+1)
    yz = np.maximum(axes[:, None], z)
    weight = np.broadcast_to(np.where((z == 0) | (z == nf//2), 1, 2), yz.shape)
    total = count = 0
    for x, mx in enumerate(axes):
        outer = np.maximum(mx, yz) > old_nyquist
        count += int(weight[outer].sum())
        total += float(np.sum(weight[outer] * np.abs(fine[x][outer])**2))
    if count != nf**3-(2*old_nyquist+1)**3:
        raise ValueError("Unexpected count of modes beyond coarse Nyquist")
    return total/count


def verify(root, workers):
    directory = root / "ics" / "level_009"
    if {p.name for p in directory.iterdir()} != set(FIELDS):
        raise ValueError("Expected seven one-fluid GRAFIC fields")
    report = {}
    for name in ["white_noise", *FIELDS]:
        coarse, _ = field_spectrum(REFERENCE, 8, name, workers)
        fine, extrema = field_spectrum(root, 9, name, workers)
        bands = shared_modes(coarse, fine)
        new = new_band_power(fine)
        if name == "white_noise":
            passed = all(b["relative_l2"] <= 1e-10 for b in bands.values()) and 0.95 <= new <= 1.05
        else:
            low = bands[BANDS[0]]
            passed = low["coherence"] >= 0.999 and low["relative_l2"] <= 0.02 and new > 0
        report[name] = dict(shared=bands, new_band_mean_power=new, fine_range=extrema, passed=passed)
        del coarse, fine
    write_report(root / "realized_modes.json", report)
    if not all(field["passed"] for field in report.values()):
        raise ValueError("Realized phase or amplitude test failed; inspect realized_modes.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    prep = commands.add_parser("stage")
    prep.add_argument("root", type=Path)
    prep.add_argument("dense", type=Path)
    check = commands.add_parser("verify")
    check.add_argument("root", type=Path)
    check.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.command == "stage":
        stage(args.root, args.dense)
    else:
        verify(args.root, args.workers)
