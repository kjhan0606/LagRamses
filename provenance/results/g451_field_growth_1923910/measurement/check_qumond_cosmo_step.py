"""Exercise two gravity epochs in the RAMSES cosmological AMR gas step."""

import argparse
import json
from pathlib import Path
import sys
import re

import numpy as np
from scipy.integrate import quad

from check_grafic_zoom_reader import HEADER, record


OMEGA = 0.0493017
H0 = 67.36
BOX_MPC = 16.
CASES = {"newtonian": (2, .02), "qumond": (2, .02), "qumond_half": (4, .01)}


def cases(paired):
    return dict(CASES, newtonian_half=(4,.01)) if paired else CASES


def write_fields(root, temperature_delta, passives=None):
    for level in (3, 4, 5):
        n = 2**level
        path = root / f"ic{level}"
        path.mkdir()
        header = HEADER.pack(n, n, n, BOX_MPC/n, 0., 0., 0., .02, OMEGA, 1.-OMEGA, H0, OMEGA)
        z, y, x = (np.indices((n, n, n)) + .5)/n
        delta = (.12*np.cos(2*np.pi*x) + .04*np.sin(2*np.pi*y))*np.sinc(1/n)
        # Mark the central 2^3 cells at each refined level so the required
        # proper-nesting buffer still leaves level-3 cells in the small box.
        extent = {3: .125, 4: .0625, 5: 0.}[level]
        mask = np.maximum.reduce([abs(x-.5), abs(y-.5), abs(z-.5)]) < extent
        # GRAFIC stores fractional temperatures relative to the initialized
        # background. Choose this independently of the chemistry fields.
        tempb = np.full_like(x, temperature_delta)
        fields = dict(deltab=delta, velbx=8*np.sin(2*np.pi*x), velby=3*np.cos(2*np.pi*y),
                      velbz=np.ones_like(x), tempb=tempb, refmap=mask)
        for slot, value in (passives or {}).items():
            fields[f'pvar_{slot:05d}'] = np.full_like(x,value)
        for name, values in fields.items():
            with (path / f"ic_{name}").open("xb") as stream:
                stream.write(record(header))
                for plane in np.asarray(values, dtype="<f4"):
                    stream.write(record(plane.tobytes()))


def write_inputs(root, cooling=False, paired=False, empty_pic=False):
    write_fields(root,1023. if cooling else 0.)
    template = Path(__file__).with_name("qumond_cosmo_step.nml.in").read_text()
    runs = dict.fromkeys(("newtonian", "qumond", "newtonian_pic", "qumond_pic"), (2, .02)) if empty_pic else cases(paired)
    for name, (steps, _) in runs.items():
        path = root / name
        path.mkdir()
        nml = template.replace("@STEPS@", str(steps)).replace("@MOND@", ".false." if name.startswith("newtonian") else ".true.")
        if name.endswith("_pic"):
            nml = nml.replace(" pic=.false.", " pic=.true.").replace(" nparttot=0", " nparttot=4096")
        if cooling:
            nml = nml.replace(" cooling=.false.",
                              " cooling=.true.\n cooling_method='original'\n cooling_varmax=256.\n"
                              " haardt_madau=.true.\n J21=0.\n z_reion=8.5")
        (path / "effective.nml").write_text(nml)


def read_epoch(path):
    with path.open() as stream:
        constants, scale, epoch = [stream.readline().split() for _ in range(3)]
        if constants[:2] != ["#", "constants"] or scale[:2] != ["#", "source_aexp"] or epoch[:2] != ["#", "epoch"]:
            raise ValueError(f"missing field epoch information in {path}")
        data = np.loadtxt(stream)
    assert np.isfinite(data).all() and (data[:, 6] > 0).all()
    return float(scale[2]), float(epoch[3]), np.array(constants[2:], dtype=float), data[data[:, 0].argsort()]


def records(log, tag, size, assign_step=False):
    rows = []
    step = -1
    lines = iter(log.splitlines())
    for line in lines:
        if "RAR_QUMOND_EVOLVE_END_V1" in line:
            step = int(line.split("RAR_QUMOND_EVOLVE_END_V1")[1].split()[0])
        if tag not in line:
            continue
        fields = line.split(tag,1)[1].split()
        while len(fields) < size:
            continuation = next(lines,None)
            if continuation is None or "RAR_" in continuation:
                raise ValueError("Truncated "+tag)
            fields.extend(continuation.split())
        if len(fields) != size:
            raise ValueError("Bad record length for "+tag)
        # Some Fortran writers omit the E for exponents with three digits.
        row = [float(re.sub(r"^([-+0-9.]+)([-+]\d{3})$", r"\1E\2", x.replace("D","E"))) for x in fields]
        rows.append([step,*row] if assign_step else row)
    out = np.asarray(rows).reshape(-1,size+int(assign_step))
    if not np.isfinite(out).all():
        raise ValueError("Nonfinite "+tag)
    return out


def cooling_receipts(log, initial, steps, dt, times, scale_factors, h0, *, integrated_seconds=None):
    tools_dir = str(Path(__file__).resolve().parents[1] / "provenance/tools")
    if tools_dir not in sys.path:
        sys.path.insert(0, tools_dir)
    from rar_evolving_thermal import thermal_accounting

    scale_factors = np.asarray(scale_factors)
    time_units = scale_factors**2 * 3.08e24/(1e5*h0)
    if integrated_seconds is not None:
        time_units = integrated_seconds/np.asarray(dt)
    elif "[RAR_FRW_CLOCK]" in log:
        raise ValueError("Unexpected integral in endpoint control")
    audit = thermal_accounting(log, initial, steps, dt, time_units, records,
                               end_times=times, scale_factors=scale_factors)
    if not np.any(audit["accepted"]):
        raise ValueError("Cooling fixture did not exchange energy")
    return audit


def proper_clock(log, a, om, ol, h):
    """Check the birth-to-return time convention independently of supercomoving dt."""
    records = [line.split()[1:] for line in log.splitlines()
               if line.strip().startswith("RAR_QUMOND_SSP_CLOCK_V1 ")]
    data = np.asarray(records, dtype=float)
    if data.shape != (len(a)-1,6) or not np.isfinite(data).all():
        raise ValueError("Incomplete stellar clock")
    steps, start, end, factor, unit, elapsed = data.T
    np.testing.assert_array_equal(steps, np.arange(len(steps)))
    np.testing.assert_array_equal(start[1:], end[:-1])
    np.testing.assert_allclose(factor, a[1:], rtol=1e-13, atol=0.)
    if np.any(end <= start):
        raise ValueError("Nonpositive proper interval")
    hubble_seconds = 3.08e24/(1.e5*h)
    hubble_gyr = hubble_seconds/(365.25*86400*1.e9)
    np.testing.assert_allclose(unit, factor**2*hubble_seconds, rtol=1e-12, atol=0.)
    np.testing.assert_allclose(elapsed, (end-start)*hubble_gyr, rtol=1e-11, atol=0.)
    def integrand(x):
        return 1/(x*np.sqrt(om/x**3+(1-om-ol)/x**2+ol))
    reference = np.array([quad(integrand,x,y)[0]*hubble_gyr for x,y in zip(a,a[1:])])
    # Same interpolation tolerance as the separate supercomoving clock check.
    np.testing.assert_allclose(elapsed, reference, rtol=.02, atol=0.)
    return dict(interval_gyr=elapsed.tolist(), integrated_gyr=float(elapsed.sum()),
                frw_interval_gyr=reference.tolist(),
                max_relative_error=float(np.max(np.abs(elapsed/reference-1))))


def record_energy(ledger, step, phase, previous_internal, old_internal, new_internal, accepted):
    """Accumulate distinct pieces of the cellwise internal energy history."""
    if phase == 0:
        if step == 0:
            ledger["first_pre_kick"] = old_internal.copy()
        else:
            ledger["transport"] += old_internal-previous_internal
    else:
        ledger["cooling"] += accepted
        ledger["join"] += (old_internal-previous_internal)-accepted
    ledger["kicks"] += new_internal-old_internal


def check_case(path, steps, dt, cooling=False, require_clock=False, ledger=None, *, external_y=.5, parent=None, integrated_seconds=None):
    log = (path / "run.log").read_text()
    assert "Run completed" in log and "IC/namelist omega_b consistent" in log
    assert log.count("RAR_QUMOND_EVOLVE_END_V1") == steps and not list(path.glob("output_*"))
    files = sorted(path.glob("composite_epoch_*_leaf.tsv"))
    assert len(files) == steps+1
    epochs = [read_epoch(f) for f in files]
    a, times, constants, states = zip(*epochs)
    assert np.all(np.diff(a) > 0)
    np.testing.assert_allclose(a[0], float(np.float32(.02)), rtol=1e-10)
    np.testing.assert_allclose(np.diff(times), dt, rtol=1e-10)
    om, ol, h = map(lambda value: float(np.float32(value)), (OMEGA, 1.-OMEGA, H0))
    # Supercomoving dt = da / (a^3 H/H0). RAMSES interpolates a discrete FRW table.
    tau_interval = quad(lambda v: 1/(v**3*np.sqrt(om/v**3+(1-om-ol)/v**2+ol)), a[0], a[-1])[0]
    np.testing.assert_allclose(tau_interval, steps*dt, rtol=.02)
    init = states[0]
    assert set(init[:, 1]) == ({3, 4, 5} if parent is None else {4, 5})
    volume = init[:, 5]**3
    np.testing.assert_allclose(volume.sum(), 1., rtol=0., atol=2e-14)
    if parent is None:
        box_mpc = BOX_MPC
        expected_delta = (.12*np.cos(2*np.pi*init[:, 2])+.04*np.sin(2*np.pi*init[:, 3]))*np.sinc(init[:, 5])
        np.testing.assert_allclose(init[:, 6], (1+expected_delta)*OMEGA/om, rtol=1e-8)
    else:
        box_mpc = parent(init)
    model_q = path.name.startswith("qumond")
    mass = []
    for scale, coeffs, state in zip(a, constants, states):
        np.testing.assert_array_equal(state[:, :6], init[:, :6])
        p = 1.5*om*scale
        a0 = 1.2e-8*3.08e24*scale**3/(1e12*h*(box_mpc*h/100)) if model_q else 0.
        np.testing.assert_allclose(coeffs, [p, a0, 0., a0*external_y, 0.], rtol=2e-12, atol=0.)
        if model_q:
            assert np.linalg.norm(state[:, 9]) > 0.
        else:
            np.testing.assert_array_equal(state[:, 7], state[:, 8])
            assert not np.any(state[:, 9])
        mass.append(volume @ state[:, 6])
    mass_error = max(abs(np.asarray(mass)/mass[0]-1))
    assert mass_error < 1e-11
    if cooling:
        thermal = cooling_receipts(log, init, steps, dt, times[1:], a[1:], h, integrated_seconds=integrated_seconds)
    else:
        assert "RAR_COOLING_COMMIT_V2" not in log
        thermal = None
    if ledger is not None:
        if thermal is None:
            raise ValueError("Thermal ledger requires active cooling")
        ledger.update(transport=np.zeros(len(init)), cooling=np.zeros(len(init)),
                      kicks=np.zeros(len(init)), join=np.zeros(len(init)))
        previous_internal = np.zeros(len(init))
    thermal_error = np.zeros(2)
    max_energy_join_error = 0.
    for step in range(steps):
        rows = np.loadtxt(path / f"gravity_kicks_{step:05d}.tsv")
        assert len(rows) == 2*len(init) and np.isfinite(rows).all()
        kicks = []
        for phase in (0, 1):
            kick = rows[rows[:, 0] == phase]
            kick = kick[kick[:, 1].argsort()]
            kicks.append(kick)
            source = states[step+phase]
            np.testing.assert_array_equal(kick[:, 1:3], source[:, :2])
            np.testing.assert_allclose(kick[:, 3], source[:, 6], rtol=2e-14)
            np.testing.assert_allclose(kick[:, 4], states[step+1][:, 6], rtol=2e-14)
            np.testing.assert_array_equal(kick[:, 5], .5*dt)
            np.testing.assert_array_equal(kick[:, 6:9], source[:, 10:13])
            dp = kick[:, 3, None]*kick[:, 5, None]*kick[:, 6:9]
            np.testing.assert_allclose(kick[:, 13:16], kick[:, 9:12]+dp, atol=2e-16, rtol=1e-13)
            # During either kick the receiver density is fixed. Gravity
            # changes kinetic energy and leaves the gas internal energy intact.
            # The first kick uses the old density for the impulse, but acts
            # on gas already updated by the hydrodynamic fluxes.
            receiver_density = kick[:, 4]
            old_kinetic = np.sum(kick[:, 9:12]**2, axis=1) / (2*receiver_density)
            new_kinetic = np.sum(kick[:, 13:16]**2, axis=1) / (2*receiver_density)
            old_internal = kick[:, 12] - old_kinetic
            new_internal = kick[:, 16] - new_kinetic
            if ledger is not None:
                record_energy(ledger, step, phase, previous_internal, old_internal,
                              new_internal, thermal["accepted"][step])
                previous_internal = new_internal
            assert np.all(old_internal > 0.) and np.all(new_internal > 0.)
            np.testing.assert_allclose(
                new_internal, old_internal, rtol=2e-12, atol=0.,
                err_msg=f"{path.name} step {step} phase {phase}: internal energy changed during gravity kick",
            )
            thermal_error[phase] = max(thermal_error[phase],
                                       np.max(np.abs(new_internal/old_internal-1)))
        start_kick, end_kick = kicks
        np.testing.assert_array_equal(start_kick[:, 13:16], end_kick[:, 9:12])
        expected_energy = start_kick[:, 16].copy()
        if thermal is not None:
            expected_energy += thermal["accepted"][step]
        np.testing.assert_allclose(end_kick[:, 12], expected_energy, rtol=2e-12, atol=0.,
                                   err_msg=f"{path.name} step {step}: energy between kicks")
        max_energy_join_error = max(max_energy_join_error,
                                    float(np.max(np.abs(end_kick[:, 12]-expected_energy))))
    assert np.linalg.norm(states[-1][:, 6]-init[:, 6]) > 0.
    report = dict(leaves=len(init), time=list(times), a=list(a), mass_relative_error=mass_error,
                frw_relative_error=abs(tau_interval/(steps*dt)-1),
                gravity_kick_max_relative_internal_energy_error=thermal_error.tolist(),
                max_energy_join_error_code=max_energy_join_error)
    if require_clock or "RAR_QUMOND_SSP_CLOCK_V1" in log:
        report["stellar_clock"] = proper_clock(log,a,om,ol,h)
    if thermal is not None:
        report["thermal"] = thermal["statistics"]
    density = states[-1][:, 6]
    momentum = end_kick[:, 13:16]
    velocity = momentum / density[:, None]
    internal_energy = end_kick[:, 16] - 0.5*np.sum(momentum*velocity, axis=1)
    endpoint = dict(density=density, peculiar_velocity=velocity, internal_energy=internal_energy,
                    acceleration=states[-1][:, 10:13])
    return report, states, endpoint


def paired_gap(weight, q, n, q_half, n_half):
    """Volume norm of the change in the signed model gap across two timesteps."""
    def inner(x,y):
        return float(weight @ (x*y).reshape(len(weight),-1).sum(axis=1))
    def norm(x):
        return np.sqrt(inner(x,x))
    coarse, fine = q-n, q_half-n_half
    c,f = norm(coarse),norm(fine)
    change = norm(fine-coarse)
    return dict(coarse_gap=c, fine_gap=f, gap_change=change,
                change_over_fine_gap=change/f if f else None,
                gap_cosine=inner(coarse,fine)/(c*f) if c and f else None,
                newtonian_step_change=norm(n_half-n), qumond_step_change=norm(q_half-q))


def verify(root, cooling=False, paired=False):
    stats, fields, endpoints = {}, {}, {}
    for name, (steps, dt) in cases(paired).items():
        stats[name], fields[name], endpoints[name] = check_case(root/name, steps, dt, cooling, paired)
    for name in cases(paired):
        np.testing.assert_array_equal(fields[name][0][:, :8], fields["qumond"][0][:, :8])
        np.testing.assert_array_equal(fields[name][-1][:, :6], fields["qumond"][-1][:, :6])
        np.testing.assert_allclose(stats[name]["a"][-1], stats["qumond"]["a"][-1], rtol=1e-12)
    density = fields["qumond"][-1][:, 6]
    weight = fields["qumond"][-1][:, 5]**3
    norm = lambda x: np.sqrt(weight @ (x*x))
    change = norm(density-fields["qumond"][0][:, 6])
    refinement = norm(density-fields["qumond_half"][-1][:, 6])
    assert refinement < change
    stats["half_step_density_difference_relative_to_evolution"] = refinement/change
    for col, name in ((6, "density"), (10, "x_force")):
        q = fields["qumond"][-1][:, col]
        diff = norm(q-fields["newtonian"][-1][:, col])/norm(q)
        assert diff > 0.
        stats[f"newtonian_qumond_relative_{name}_difference"] = diff
    metrics = {}
    for quantity, q in endpoints["qumond"].items():
        amplitudes = [q, endpoints["qumond_half"][quantity]-q, endpoints["newtonian"][quantity]-q]
        # Treat components of a vector as a single field with the same leaf volume.
        reference, temporal, model_gap = (
            norm(np.linalg.norm(value, axis=1)) if value.ndim == 2 else norm(value)
            for value in amplitudes
        )
        metrics[quantity] = dict(half_step_difference_over_qumond_norm=temporal/reference if reference else None,
                                 newtonian_difference_over_qumond_norm=model_gap/reference if reference else None,
                                 half_step_difference_over_model_gap=temporal/model_gap if model_gap else None)
    stats["matched_endpoint_volume_weighted_l2"] = metrics
    if paired:
        for name in cases(paired):
            np.testing.assert_allclose(stats[name]["stellar_clock"]["integrated_gyr"],
                                       stats["qumond"]["stellar_clock"]["integrated_gyr"],
                                       rtol=1e-8, atol=0.)
        stats["paired_step_gap_l2_code_units"] = {
            key: paired_gap(weight, *(endpoints[name][key] for name in
                            ("qumond","newtonian","qumond_half","newtonian_half")))
            for key in endpoints["qumond"]}
    print(json.dumps(stats, indent=2, allow_nan=False))


def check_empty_exports(path, steps):
    log = (path / "run.log").read_text()
    if log.count("RAR_EMPTY_PIC_GRAFIC_V1") != 1:
        raise ValueError("missing empty GRAFIC initialization")
    # Intel list-directed I/O wraps these numeric records over multiple lines.
    sources = records(log,"RAR_NATIVE_PARTICLE_SOURCE_V1",7)
    ends = records(log,"RAR_NATIVE_PARTICLE_END_V1",4)
    if (len(sources)!=steps+1 or len(ends)!=steps or np.any(sources[:,2:]) or np.any(ends[:,2:])
            or not np.array_equal(ends[:,0],np.arange(steps))
            or not np.array_equal(sources[:,0],np.r_[0,np.arange(steps)])
            or not np.array_equal(sources[1:,1],ends[:,1]) or np.any(np.diff(sources[:,1])<=0)):
        raise ValueError("Missing, mistimed or nonempty particle records")
    for pattern, count in (("particles_epoch_*", steps+1), ("particle_step_*", steps)):
        files = sorted(path.glob(pattern))
        expected = [path/pattern.replace("*",f"{i:05d}.tsv") for i in range(count)]
        if files != expected:
            raise ValueError(f"Missing or unexpected particle tables for {pattern}")
        for table in files:
            lines = table.read_text().splitlines()
            if not lines or any(not line.startswith("#") for line in lines):
                raise ValueError(f"unexpected particle data in {table}")
            if pattern.startswith("particles_"):
                if len(lines)!=3 or not lines[0].endswith(" baryon") or not lines[1].startswith("# epoch "):
                    raise ValueError("Unexpected particle header or role")
                epoch = int(table.stem.split("_")[-1])
                if not np.allclose(np.asarray(lines[1].split()[2:],float),sources[epoch,:2],rtol=0.,atol=2.e-13):
                    raise ValueError("Particle table clock disagrees with log")
            elif len(lines)!=1 or not lines[0].startswith("# slot id "):
                raise ValueError("Unexpected particle step header")
    return sources[:,1]


def verify_empty_pic(root):
    report = {}
    for model in ("newtonian", "qumond"):
        base, pic = root/model, root/(model+"_pic")
        particle_times = check_empty_exports(pic, 2)
        if "RAR_NATIVE_PARTICLE_" in (base/"run.log").read_text():
            raise ValueError("particle control unexpectedly active")
        reference = check_case(base, 2, .02, cooling=True, require_clock=True)[0]
        trial = check_case(pic, 2, .02, cooling=True, require_clock=True)[0]
        np.testing.assert_allclose(particle_times,trial["time"],rtol=0.,atol=2.e-13)
        if reference != trial:
            raise ValueError(f"{model} clock, gas or cooling diagnostics changed")
        for pattern in ("composite_*.tsv", "gravity_kicks_*.tsv"):
            files = {f.name for f in base.glob(pattern)}
            if not files or files != {f.name for f in pic.glob(pattern)}:
                raise ValueError(f"inconsistent table set for {pattern}")
            for name in files:
                if (base/name).read_bytes() != (pic/name).read_bytes():
                    raise ValueError(f"{model} PIC changed {name}")
        report[model] = dict(reference=reference, live_particles=0, identical_field_and_kick_tables=True)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("command", choices=("prepare", "check"))
    cli.add_argument("root", type=Path)
    cli.add_argument("--cooling", action="store_true", help="Prepare or verify an active original cooling run")
    cli.add_argument("--paired", action="store_true", help="Repeat Newtonian gravity at the half step")
    cli.add_argument("--empty-pic", action="store_true")
    args = cli.parse_args()
    if args.empty_pic and (args.paired or not args.cooling):
        cli.error("--empty-pic requires --cooling without --paired")
    if args.command == "prepare":
        write_inputs(args.root, args.cooling, args.paired, args.empty_pic)
    elif args.empty_pic:
        verify_empty_pic(args.root)
    else:
        verify(args.root, args.cooling, args.paired)
