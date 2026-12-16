"""Compare native FDM forces on identical signed physical modes at three resolutions."""
import argparse
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from analyze_qumond_spherical_reference import read_uniform_gravity_fields
from check_fdm_clock import audit
from check_fdm_grafic_phase import read_grafic
from check_grafic_zoom_reader import HEADER, record
from fdm_timestep_convergence import poisson_force


def init(parent, target, n, amplitude_scale=1.0):
    modes = json.loads((parent / "signed_modes.json").read_text())
    vectors = np.asarray(modes["vectors"], dtype=int)
    offsets = np.asarray(modes["offsets_rad"])
    directions = vectors / np.linalg.norm(vectors, axis=1)[:, None]
    header, _ = read_grafic(parent / "ic/ic_deltac")
    if header[:3] != (32, 32, 32) or n not in (32, 64, 128, 256) or tuple(header[4:7]) != (0., 0., 0.):
        raise ValueError("Expected the periodic z=99 few-mode parent")
    # Reproduce the parent phase at its physical cell centres before refining.
    x = (np.arange(n) + .5) / n - .5 / 32
    zz, yy, xx = np.meshgrid(x, x, x, indexing="ij", sparse=True)
    angle = np.array([2*np.pi*(i*xx+j*yy+k*zz) + phase
                      for (i,j,k), phase in zip(vectors, offsets, strict=True)])
    fields = {"posc"+axis: np.zeros((n,)*3) for axis in "xyz"}
    for species in ("b", "c"):
        density = amplitude_scale * np.asarray(modes["amplitudes"]["delta"+species])
        velocity = amplitude_scale * np.asarray(modes["amplitudes"]["vel"+species])
        fields["delta"+species] = np.einsum("i,ijkl->jkl", density, np.cos(angle))
        if np.min(fields["delta"+species]) <= -1.0:
            raise ValueError("Scaled mode amplitudes produce nonpositive density")
        values = np.einsum("i,ia,ijkl->ajkl", velocity, directions, np.sin(angle))
        fields.update({"vel"+species+axis: value for axis, value in zip("xyz", values, strict=True)})
    fraction = header[-1]/header[8]
    fields["delta"] = fraction*fields["deltab"] + (1-fraction)*fields["deltac"]
    for name, values in fields.items():
        if n == 32 and amplitude_scale == 1.0:
            _, coarse = read_grafic(parent / "ic" / ("ic_"+name))
            np.testing.assert_allclose(values.T, coarse, rtol=3.e-6, atol=2.e-10)
        with (target / "ic" / ("ic_"+name)).open("xb") as out:
            out.write(record(HEADER.pack(n,n,n, header[3]*32/n, *header[4:])))
            for plane in values.astype("<f4"):
                out.write(record(plane.tobytes()))


def coefficients(path, vectors, expected_a, *, split_sources=False):
    with h5py.File(path, "r") as snapshot:
        attrs = snapshot["header"].attrs
        a = float(attrs["aexp"].item())
        omega = float(attrs["omega_m"].item())
        step = int(attrs["nstep_coarse"].item())
    np.testing.assert_allclose(a, expected_a, rtol=1.e-11, atol=0)
    gas, _, box, n = read_uniform_gravity_fields(path, ("uold_1",), group="hydro")
    wave, _, wave_box, wave_n = read_uniform_gravity_fields(path, ("psi_re", "psi_im"))
    if (box, wave_box, wave_n) != (1., 1., n):
        raise ValueError("Unexpected periodic code box")
    # The native saved force is sourced at the beginning of the last step.
    wave_density = np.sum(wave**2, axis=0)
    header = {"aexp": a, "omega_m": omega}
    fields = poisson_force(gas[0] + wave_density, header)
    # Convert array-index Fourier phase to cell-centred physical coordinates.
    phases = np.exp(-1j*np.pi*np.sum(vectors,axis=1)/n)
    mode_index = tuple(vectors.T)
    def project(force):
        return np.array([np.fft.fftn(field)[mode_index] / n**3 * phases for field in force]).T

    amplitudes = project(fields)
    supported = float(2*np.sum(abs(amplitudes)**2)/np.mean(np.sum(fields**2,axis=0)))
    masses = [float(gas.mean()), float(wave_density.mean())]
    if split_sources:
        amplitudes = np.stack([
            amplitudes, project(poisson_force(gas[0], header)), project(poisson_force(wave_density, header))
        ])
    return n, step, amplitudes, supported, masses


def report(root, time_reference, parent, end):
    vectors = np.asarray(json.loads((parent/"signed_modes.json").read_text())["vectors"], dtype=int)
    frames = ("synchronous", "count")
    records, force = {}, {}
    initial_a = float(np.float32(.01))
    for frame in frames:
        for n in (32, 64, 128):
            run = time_reference/f"{frame}_0.003125" if n == 32 else root/f"{frame}_{n}"
            actual, step, amplitudes, covered, masses = coefficients(run/"output_00002/data_00002.h5",vectors,end)
            _, initial_step, _, _, initial_mass = coefficients(run/"output_00001/data_00001.h5",vectors,initial_a)
            if initial_step != 0:
                raise ValueError("Expected the unevolved initial density")
            np.testing.assert_allclose(masses, initial_mass, rtol=1.e-9, atol=0)
            if actual != n or not 0 < covered <= 1+1.e-12:
                raise ValueError("Wrong mesh or mode covariance")
            lines = (run/"run.log").read_text().splitlines()
            level = n.bit_length()-1
            clock = audit(lines, level, step)
            if not clock["matched"] or clock["levels"][level]["representation"] != "wave":
                raise ValueError("Unmatched FDM and gas clocks")
            records[f"{frame}_{n}"] = dict(steps=step, seed_mode_force_power_fraction=covered)
            force[frame,n] = amplitudes

    def norm(x):
        return float(np.linalg.norm(x))

    paired = {n:force["count",n]-force["synchronous",n] for n in (32,64,128)}
    refinement = {}
    for low, high in ((32,64),(64,128)):
        reference = norm(force["synchronous",high])
        refinement[f"{low}_to_{high}"] = dict(
            synchronous_change=norm(force["synchronous",high]-force["synchronous",low])/reference,
            count_change=norm(force["count",high]-force["count",low])/norm(force["count",high]),
            convention_vector_change=norm(paired[high]-paired[low])/reference,
            convention_vector_fractional_change=norm(paired[high]-paired[low])/norm(paired[high]))
    return dict(endpoint=end, vectors=vectors.tolist(), records=records, refinement=refinement,
                convention_difference={n:norm(paired[n])/norm(force["synchronous",n]) for n in paired})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    subparser = parser.add_subparsers(dest="mode", required=True)
    stage = subparser.add_parser("init")
    for arg in ("parent","target"):
        stage.add_argument(arg,type=Path)
    stage.add_argument("n",type=int)
    stage.add_argument("--amplitude-scale", type=float, default=1.0)
    compare = subparser.add_parser("report")
    for arg in ("root","time_reference","parent"):
        compare.add_argument(arg,type=Path)
    compare.add_argument("end",type=float)
    args = parser.parse_args()
    if args.mode == "init":
        if not np.isfinite(args.amplitude_scale) or args.amplitude_scale == 0:
            parser.error("Expected a finite, nonzero amplitude multiplier")
        init(args.parent,args.target,args.n,args.amplitude_scale)
    else:
        json.dump(report(args.root,args.time_reference,args.parent,args.end),sys.stdout,indent=2,allow_nan=False)
        print()
