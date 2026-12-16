"""Evolve a weak gas mode between the parallel and transverse QUMOND Jeans thresholds."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from paired_parent_ic import store
from qumond_directional_wave import CASES, OMEGA

A = .01
GAMMA = 5/3
K = 2*np.pi
AMPLITUDE = 1.e-5
STIFFNESS = 1.6
LEVELS = (4, 5)
STEPS = {"coarse": (2, .5), "fine": (4, .25)}
MODELS = ("newton", "parallel", "transverse")
GAIN = {"newton": 1., "parallel": 4/3, "transverse": 2.}


def prepare(root, template, levels, cadences):
    # Match k² c_s² / (4*pi*G*rho) at the initial epoch with the native
    # adiabatic GRAFIC temperature default and the supercomoving velocity unit.
    temperature_over_mu = 1.356e-2/A**2
    sound_speed = np.sqrt(GAMMA*1.380649e-23*temperature_over_mu/1.66053906660e-27)
    box = A*K*sound_speed/(1.e5*np.sqrt(STIFFNESS*1.5*OMEGA*A))
    for level in levels:
        n = 2**level
        ic = root/f"ic{level}"
        ic.mkdir()
        zero = np.zeros((n, n, n))
        wave = AMPLITUDE*np.sinc(1/n)*np.cos(K*(np.arange(n)+.5)/n)
        contrast = np.broadcast_to(wave, zero.shape)
        temp = np.expm1((GAMMA-1)*np.log1p(contrast))
        for field, array in dict(deltab=contrast, velbx=zero, velby=zero, velbz=zero, tempb=temp).items():
            store(ic/f"ic_{field}", array, OMEGA, scale_factor=A, box_mpc_h=box)
        for model in MODELS:
            for cadence in cadences:
                steps, _ = STEPS[cadence]
                case = root/f"{level}_{model}_{cadence}"
                case.mkdir()
                external = CASES.get(model, (0., 0., 0.))
                text = template.read_text().format(level=level, cap=level+1, ngrid=n**3,
                                                   vector=",".join(map(str, external)))
                text = text.replace(" nstepmax=0", f" nstepmax={steps}")
                if model == "newton":
                    text = text.replace(" use_mond=.true.", " use_mond=.false.")
                (case/"effective.nml").write_text(text)
    (root/"box_mpc_h.txt").write_text(f"{box:.17g}\n")


def leaf_mode(case, epoch, n):
    data = []
    headers = []
    paths = sorted(case.glob(f"composite_epoch_{epoch:05d}_rank*_leaf.tsv"))
    if len(paths) != 2:
        raise ValueError(f"Incomplete publication in {case}, epoch {epoch}")
    for path in paths:
        with path.open() as stream:
            constants, scale, clock = (stream.readline().split() for _ in range(3))
        if (constants[:2], scale[:2], clock[:2]) != (["#", "constants"], ["#", "source_aexp"], ["#", "epoch"]):
            raise ValueError(f"Unexpected publication header in {path}")
        headers.append(np.array([*constants[2:], scale[2], *clock[2:]], dtype=float))
        data.append(np.loadtxt(path, usecols=(1, 2, 3, 4, 5, 6, 7, 8)))
    np.testing.assert_array_equal(*headers)
    points = np.concatenate(data)
    cells = np.floor(points[:,1:4]*n).astype(int)
    if len(points) != n**3 or len(np.unique(cells, axis=0)) != n**3 or np.any(points[:,0] != np.log2(n)):
        raise ValueError("Unexpected mesh geometry")
    np.testing.assert_allclose(points[:,4], 1/n, rtol=0., atol=1.e-14)
    mode = np.exp(-1j*K*points[:,1])
    rho, pn, pq = points[:,5:8].T
    coeff = (rho-rho.mean()) @ mode/len(rho)
    phin, phiq = (pn @ mode/len(rho), pq @ mode/len(rho))
    if coeff.real <= 0 or abs(coeff.imag) > 1.e-8*coeff.real or phin == 0:
        raise ValueError("Density mode vanishes or has an unexpected phase")
    fourpi, a0, *_, a, step, time = headers[0]
    external = float(np.linalg.norm(headers[0][2:5]))
    return dict(step=int(step), time=float(time), a=float(a), gravity=float(fourpi*rho.mean()),
                mode=float(coeff.real), gain=float((phiq/phin).real),
                gain_imag=float((phiq/phin).imag), external_over_a0=external/a0 if external else 0.,
                wave_over_external=float(2*K*abs(phin)/external) if external else None)


def early_sound_speed_squared(case, n):
    files = sorted(case.glob("gravity_kicks_00000_rank*.tsv"))
    if len(files) != 2:
        raise ValueError("Missing kick ledger for checking the early pressure scale")
    rows = np.concatenate([np.loadtxt(path, usecols=(0, 4, 9, 10, 11, 12)) for path in files])
    phase = rows[rows[:,0] == 0]
    if len(phase) != n**3 or not np.isfinite(phase).all() or np.any(phase[:,1] <= 0.):
        raise ValueError("Expected a complete positive gas state in the first kick ledger")
    # Phase zero samples the first transported cells before their gravity kick.
    # The weak adiabatic wave changes the mean sound speed only at second order.
    velocity = phase[:,2:5]/phase[:,1,None]
    thermal = phase[:,5]/phase[:,1] - .5*np.sum(velocity**2, axis=1)
    if np.any(thermal <= 0.):
        raise ValueError("Invalid thermal energy in early pressure check")
    return float(GAMMA*(GAMMA-1)*thermal.mean())


def audit(case, level, model, cadence, reference):
    n = 2**level
    steps, timestep = STEPS[cadence]
    history = [leaf_mode(case, epoch, n) for epoch in range(steps+1)]
    time = np.array([row["time"] for row in history])
    time -= time[0]
    np.testing.assert_allclose(time, np.arange(steps+1)*timestep, rtol=0., atol=1.e-11)
    np.testing.assert_allclose([row["gain"] for row in history], GAIN[model], rtol=1.e-3, atol=0.)
    if any(abs(row["gain_imag"]) > 1.e-6 or (row["wave_over_external"] or 0.) > .01 for row in history):
        raise ValueError("Gravity leaves the linear external-field regime")
    gravity = np.array([row["gravity"] for row in history])
    if reference is None:
        pressure = K*K*early_sound_speed_squared(case, n)
    else:
        pressure = reference["pressure_to_newtonian"]*gravity[0]
    np.testing.assert_allclose(pressure/gravity[0], STIFFNESS, rtol=.005)
    expectation = solve_ivp(
        lambda t, y: [y[1], (GAIN[model]*np.interp(t,time,gravity)-pressure)*y[0]],
        (time[0], time[-1]), [1., 0.], rtol=1.e-11, atol=1.e-13,
    )
    if not expectation.success:
        raise ValueError(expectation.message)
    measured = history[-1]["mode"]/history[0]["mode"] - 1
    expected = float(expectation.y[0,-1]-1)
    return dict(level=level, model=model, step=timestep, initial_a=history[0]["a"],
                final_a=history[-1]["a"], measured_fractional_change=measured,
                predicted_fractional_change=expected, relative_error=abs(measured/expected-1),
                sign_matches=bool(measured*expected > 0), pressure_to_newtonian=pressure/gravity[0],
                history=history)


def analyze(root, output, levels, cadences, reference_path):
    references = {} if reference_path is None else {
        row["model"]: row for row in json.loads(reference_path.read_text())
        if row["level"] == 5 and row["step"] == STEPS["fine"][1]
    }
    if reference_path and set(references) != set(MODELS):
        raise ValueError("Expected the three matched finer-time pressure checks at level five")
    rows = [audit(root/f"{level}_{model}_{cadence}", level, model, cadence, references.get(model))
            for level in levels for model in MODELS for cadence in cadences]
    np.testing.assert_allclose([r["final_a"] for r in rows], rows[0]["final_a"], rtol=0., atol=1.e-12)
    with output.open("x") as stream:
        json.dump(rows, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "analyze"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--template", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--high-resolution", action="store_true")
    parser.add_argument("--pressure-reference", type=Path)
    args = parser.parse_args()
    levels = (6,) if args.high_resolution else LEVELS
    cadences = ("fine",) if args.high_resolution else tuple(STEPS)
    if args.action == "prepare":
        prepare(args.root, args.template, levels, cadences)
    else:
        if args.high_resolution != bool(args.pressure_reference):
            parser.error("Use the measured lower-grid pressure reference only for the high-resolution replay")
        analyze(args.root, args.output or args.root/"pressure_wave.json",
                levels, cadences, args.pressure_reference)
