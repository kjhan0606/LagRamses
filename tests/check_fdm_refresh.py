"""Joint two-interval check for uniform FDM with no collisionless particles."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from check_fdm_first_force import check_force, paired_shift, read_uniform_gravity_fields
from check_fdm_wave_step import read_step, propagate
from analyze_qumond_spherical_reference import periodic_poisson, fourth_order_force
from check_fdm_clock import audit


def split_response(initial, gas, measured, source_initial, source_next, dt, hbar, norm):
    """Wave contribution to the next force at fixed gas and expansion factor."""
    if (not np.isfinite([source_initial,source_next,dt,hbar,norm]).all()
            or min(source_initial,source_next,dt,hbar,norm)<=0
            or gas.shape!=initial.shape or measured.shape!=initial.shape
            or not np.isfinite([gas,measured]).all() or np.any(gas<0) or np.any(measured<0)):
        raise ValueError("Invalid wave response inputs")
    dx = 1./len(initial)
    density = initial.real**2+initial.imag**2
    gas_phi,wave_phi = [periodic_poisson(rho,dx)*(source_initial/(4*np.pi))
                        for rho in (gas,density)]
    def endpoint(phi):
        return abs(propagate(initial,phi,dt,hbar))**2
    free = endpoint(np.zeros_like(gas_phi))
    gas_only = endpoint(gas_phi)
    wave_only = endpoint(wave_phi)
    both = endpoint(gas_phi+wave_phi)
    def response(delta):
        phi = periodic_poisson(delta,dx)*(source_next/(4*np.pi))
        return fourth_order_force(phi,dx).ravel()/norm
    components = dict(free=free-density,gas=gas_only-free,self_gravity=wave_only-free,
                      interaction=(both-wave_only)-(gas_only-free),replay_error=measured-both)
    vectors = np.stack([response(d) for d in components.values()])
    observed = response(measured-density)
    gram = vectors@vectors.T
    if not np.isfinite(gram).all():
        raise ValueError("Invalid wave force budget")
    np.testing.assert_allclose(vectors.sum(axis=0),observed,rtol=1.e-10,atol=1.e-13)
    np.testing.assert_allclose(gram.sum(),observed@observed,rtol=1.e-10,atol=1.e-14)
    return dict(order=list(components),relative_force_gram=gram.tolist(),
                relative_l2=np.linalg.norm(vectors,axis=1).tolist(),
                total_relative_l2=float(np.linalg.norm(observed)))


def refresh(root, *, signed=False):
    lines = (root/"run.log").read_text().splitlines()
    with h5py.File(root/"output_00001/data_00001.h5") as initial:
        level = int(np.asarray(initial["header"].attrs["levelmin"]).item())
        omega_m = float(np.asarray(initial["header"].attrs["omega_m"]).item())
    hbar = json.loads((root/"summary.json").read_text())["hbar_code"]
    clock = audit(lines, level, 2)
    if (not clock["matched"] or set(clock["levels"])!={level}
            or clock["levels"][level]["representation"]!="wave"):
        raise ValueError("Expected two uniform synchronized wave intervals")
    rows = [line.split("RAR_FDM_CLOCK_V1",1)[1].split() for line in lines if "RAR_FDM_CLOCK_V1" in line]
    force, wave = [], []

    def response(initial,gas,measured,source_next,norm):
        source_initial = 1.5*force[0]["initial_a"]*omega_m
        return split_response(initial,gas,measured,source_initial,source_next,
                              wave[0]["elapsed"],hbar,norm)

    for start, row in enumerate(rows):
        current = check_force(root, start, signed=signed and start == 0,
                              fit_components=not signed,
                              wave_response=response if start else None)
        if start:
            np.testing.assert_allclose(current["wave_response"]["total_relative_l2"],
                                       current["wave_update"]["force_shift_relative_l2"],
                                       rtol=1.e-10,atol=1.e-12)
        force.append(current)
        replay = read_step(root, start)
        if replay["clock"] not in ("elapsed_interval","equal_intervals"):
            raise ValueError("Lagged wave update")
        for j in (0,1):
            i = start+1+j
            with h5py.File(root/f"output_{i:05d}/data_{i:05d}.h5") as h:
                time = float(np.asarray(h["header"].attrs["time"]).item())
            if time != float(row[5+j]):
                raise ValueError("Driver and snapshot time disagree")
        np.testing.assert_allclose([float(row[i]) for i in (7,8,9)],replay["elapsed"],rtol=1.e-13,atol=0.)
        wave.append(replay)
    resolved = all(force[1][key+"_update"]["resolved"] for key in ("wave","gas"))
    return dict(clock=clock, force=force, wave=wave, both_source_updates_resolved=resolved)


def compare_density_frames(sync, count, current):
    """Compare force differences recovered from each pair of stored density fields."""
    prior = json.loads((sync/"refresh.json").read_text())
    state = [json.loads((root/"signed_modes.json").read_text()) for root in (sync,count)]
    for key in ("z","H_km_s_Mpc","curvature_amplitude","vectors","offsets_rad","interpolated_reference"):
        if state[0][key] != state[1][key]:
            raise ValueError(f"Unmatched transfer settings in {key}")
    if prior["clock"] != json.loads(json.dumps(current["clock"])):
        raise ValueError("Density comparison requires identical evolution intervals")
    first = paired_shift(prior["force"][0]["signed_modes"], current["force"][0]["signed_modes"])
    intervals = []
    for step in range(2):
        start = f"{step+1:05d}"
        end = f"{step+2:05d}"
        gas_wave = []
        exact_force = []
        metadata = []
        for root in (sync,count):
            source = root/f"output_{start}/data_{start}.h5"
            saved = root/f"output_{end}/data_{end}.h5"
            epochs = []
            for path in (source,saved):
                with h5py.File(path) as snap:
                    header = snap["header"].attrs
                    epochs.append(tuple(float(header[key].item()) for key in ("aexp","time","omega_m")))
            metadata.append(epochs)
            a, _, omega_m = epochs[0]
            gas, _, box, n = read_uniform_gravity_fields(source,("uold_1",),group="hydro")
            wave, _, wb, wn = read_uniform_gravity_fields(source,("psi_re","psi_im"))
            field, _, fb, fn = read_uniform_gravity_fields(saved,("f_1","f_2","f_3"))
            if (box,wb,fb,n,wn,fn) != (1,1,1,32,32,32):
                raise ValueError("Expected the common periodic FDM mesh")
            gas_wave.append((gas[0],np.sum(wave**2,axis=0)))
            exact_force.append(field)
        if metadata[0] != metadata[1]:
            raise ValueError("Stored force fields refer to different epochs")
        low, high = gas_wave
        dx = 1./n
        sources = [fourth_order_force(periodic_poisson(right-left,dx)*(1.5*a*omega_m/(4*np.pi)),dx)
                   for left,right in zip(low,high,strict=True)]
        predicted = sum(sources)
        actual = exact_force[1]-exact_force[0]
        if not np.isfinite(actual).all() or not np.isfinite(predicted).all():
            raise ValueError("Invalid force comparison")
        reference = float(np.linalg.norm(exact_force[0]))
        # Use the force tolerances from each individual discrete replay.
        bound = 1.e-7*sum(np.linalg.norm(f) for f in exact_force)
        discrepancy = float(np.linalg.norm(actual-predicted))
        if discrepancy > bound or reference <= 0:
            raise ValueError("Paired force disagrees with the Poisson solve of the density difference")
        spectra = [np.fft.fftn(f,axes=(1,2,3))*2/n**3 for f in (actual,*sources)]
        modes = []
        for vector in state[0]["vectors"]:
            coefficients = [f[(slice(None),*vector)] for f in spectra]
            modes.append(dict(vector=vector, measured_norm=float(np.linalg.norm(coefficients[0])),
                              predicted_norm=float(np.linalg.norm(sum(coefficients[1:]))),
                              gas_norm=float(np.linalg.norm(coefficients[1])),
                              wave_norm=float(np.linalg.norm(coefficients[2]))))
        intervals.append(dict(source_a=a, output_a=metadata[0][1][0],
                              relative_shift=float(np.linalg.norm(actual)/reference),
                              relative_discrepancy=discrepancy/reference,
                              relative_replay_bound=bound/reference, modes=modes))
    return dict(first_interval_signed=first, intervals=intervals)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--signed", action="store_true")
    parser.add_argument("--sync-run", type=Path)
    args = parser.parse_args()
    result = refresh(args.root, signed=args.signed)
    if args.sync_run:
        result["paired_intervals"] = compare_density_frames(args.sync_run,args.root,result)
    print(json.dumps(result, indent=2, allow_nan=False))
    if not args.signed and not result["both_source_updates_resolved"]:
        raise SystemExit("Source refresh inconclusive at the force tolerance")
