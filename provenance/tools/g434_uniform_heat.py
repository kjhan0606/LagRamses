"""Compare homogeneous radiative and adiabatic gas and audit the full zoom cooling logs."""
import argparse
import json
from pathlib import Path
import re
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
from check_qumond_cosmo_step import records
from paired_parent_ic import store

INITIAL_A = .01
TEMPERATURE_OVER_MU_K = 133.178695024561
STEPS = {"fine": (24, .085), "coarse": (12, .170), "finer": (48, .0425)}
PHYSICS = ("radiative", "adiabatic")


def prepare(root, template, radiative_only, amr=False):
    base = template.read_text()
    for physics in (("radiative",) if radiative_only else PHYSICS):
        radiative = physics == "radiative"
        folder = root / physics
        # GRAFIC uses a fractional correction to the default gas temperature.
        fallback = 1.356e-2 / float(np.float32(INITIAL_A))**2
        correction = 0. if radiative else TEMPERATURE_OVER_MU_K / fallback - 1
        for level in ((4, 5) if amr else (4,)):
            n = 2**level
            ic = folder / f"ic{level}"
            ic.mkdir(parents=True)
            zero = np.zeros((n, n, n))
            phase = 2*np.pi*(np.arange(n)+.5)/n
            amplitude = 1e-5 * (np.sinc(1/n) if amr else 1.)
            density = np.broadcast_to(amplitude*np.cos(phase), zero.shape)
            fields = dict(deltab=density, velbx=zero, velby=zero, velbz=zero,
                          tempb=zero+correction)
            if amr:
                refmap = zero.copy()
                if level == 4:
                    refmap[4:12, 4:12, 4:12] = 1.
                fields["refmap"] = refmap
            for name, data in fields.items():
                store(ic / f"ic_{name}", data, .0493017, scale_factor=INITIAL_A)
        for key, (steps, _) in STEPS.items():
            case = folder / key
            case.mkdir()
            text = base.format(level=4, cap=5, ngrid=8192, vector="0.,0.,0.")
            text = text.replace(" nstepmax=0", f" nstepmax={steps}")
            if amr:
                text = text.replace(" grafic_nreaders=1", " initfile(2)='../ic5'\n grafic_nreaders=1")
                text = text.replace(" ivar_refine=0",
                                    " ivar_refine=0\n ic_refmap_fixed=.true.\n m_refine=2*1.0d6")
            if radiative:
                text = text.replace(" cooling=.false.",
                                    " cooling=.true.\n cooling_method='original'\n haardt_madau=.true.\n"
                                    " cooling_varmax=4.0d0\n J21=0.0d0\n z_reion=8.5d0")
            (case / "effective.nml").write_text(text)


def inventory(log, tag, version=1):
    joined = re.sub(rf"RAR_GLOBAL_INVENTORY_V{version}\s*",f"RAR_GLOBAL_INVENTORY_V{version}",log)
    return records(joined, f"RAR_GLOBAL_INVENTORY_V{version}{tag}", {1:33,2:35}[version])


def cooling_ledger(log):
    before = inventory(log, "before_cooling", 2)
    after = inventory(log, "after_cooling", 2)
    if before.shape != after.shape or before.size == 0:
        raise ValueError("Incomplete radiative update ledger")
    np.testing.assert_array_equal(before[:,:6], after[:,:6])
    np.testing.assert_allclose(before[:,6:9], after[:,6:9], atol=1e-17, rtol=1e-9)
    return before, after, float(np.sum(after[:,9]-before[:,9]))


def kick_state(case, step, phase, amr):
    paths = sorted(case.glob(f"gravity_kicks_{step:05d}_rank*.tsv"))
    if len(paths) != 2:
        raise ValueError(f"Missing gas kick ledger in {case}, step {step}")
    rows = np.concatenate([np.loadtxt(path) for path in paths])
    rows = rows[rows[:,0] == phase]
    if not np.isfinite(rows).all() or np.any(rows[:,4] <= 0):
        raise ValueError(f"Unexpected leaf kick ledger in {case}")
    levels, counts = np.unique(rows[:,2], return_counts=True)
    expected = {4: 16**3-8**3, 5: 8**4} if amr else {4: 16**3}
    if dict(zip(levels, counts)) != expected:
        raise ValueError(f"Unexpected occupied levels in {case}, step {step}: {levels}, {counts}")
    volumes = 8.**(-rows[:,2])
    np.testing.assert_equal(volumes.sum(), 1.)
    if phase == 0:
        velocity, total = rows[:,9:12], rows[:,12]
    else:
        velocity, total = rows[:,13:16], rows[:,16]
    mass = float(volumes @ rows[:,4])
    kinetic = float(volumes @ (.5*np.sum(velocity**2, axis=1)/rows[:,4]))
    return mass, float(volumes @ total), kinetic


def homogeneous(case, steps, timestep, radiative, amr):
    log = (case / "run.log").read_text()
    end = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    if len(end) != steps:
        raise ValueError(f"Missing completed gas intervals in {case}")
    np.testing.assert_allclose(end[:,3], timestep, atol=1e-12, rtol=0.)
    mass0, energy0, kinetic0 = kick_state(case, 0, 0, amr)
    mass, energy, kinetic = kick_state(case, steps-1, 1, amr)
    np.testing.assert_allclose(mass0, mass, atol=0., rtol=1e-12)
    final_a = None
    net = 0.
    if radiative:
        before, after, net = cooling_ledger(log)
        base = before[:,3] == 4
        expected = {4: steps, 5: steps} if amr else {4: steps}
        levels, counts = np.unique(before[:,3], return_counts=True)
        if dict(zip(levels, counts)) != expected:
            raise ValueError(f"Incomplete cooling ledger in {case}: {levels}, {counts}")
        final_a = float(after[base][-1,2])
    elif inventory(log, "after_cooling", 2).size:
        raise ValueError("Adiabatic control has radiative updates")
    return dict(steps=steps, timestep=timestep, final_time=float(end[-1,2]), final_a=final_a,
                mass=mass, initial_energy=energy0-kinetic0, final_energy=energy-kinetic, cooling_change=net,
                total_energy_change=energy-energy0, noncooling_total_change=energy-energy0-net,
                kinetic_change=kinetic-kinetic0)


def zoom(log_path):
    log = log_path.read_text()
    before, after, cooling = cooling_ledger(log)
    energy = inventory(log, "after_native_birth")[-1,7]
    initial = inventory(log, "before_native_return")[0,7]
    return dict(rows=len(after), cooling=float(cooling), final_energy=float(energy),
                first_precooling_energy=float(initial), first_a=float(before[0,2]),
                final_a=float(after[-1,2]))


def analyze(root, zoom_paths, amr):
    labels = ("radiative",) if amr else PHYSICS
    products = {label:{key:homogeneous(root/label/key,steps,dt,label=="radiative",amr)
                      for key,(steps,dt) in STEPS.items()} for label in labels}
    all_cases = [case for group in products.values() for case in group.values()]
    for key, tolerance in (("final_time",1e-11),("final_a",1e-12)):
        values = [row[key] for row in all_cases if row[key] is not None]
        np.testing.assert_allclose(values, values[0], rtol=0., atol=tolerance)
    per_mass = [row["initial_energy"]/row["mass"] for row in all_cases]
    np.testing.assert_allclose(per_mass,per_mass[0],rtol=1.e-8,atol=0.)
    deviations = [
        (key,physics,
         float(np.log(row["final_energy"]/products[physics]["fine"]["final_energy"])))
        for physics,cases in products.items() for key,row in cases.items()
    ]
    if amr:
        return dict(amr=products, amr_log_energy_relative_to_fine=deviations)
    first,second = [zoom(path) for path in zoom_paths]
    np.testing.assert_allclose(first["final_a"],second["final_a"],atol=0.,rtol=1e-11)
    difference = second["final_energy"] - first["final_energy"]
    cooling_difference = second["cooling"]-first["cooling"]
    return dict(uniform=products, uniform_log_energy_relative_to_fine=deviations,
                zoom=dict(fine=first,coarse=second,energy_difference=difference,
                          cooling_difference=cooling_difference,
                          remaining_difference=difference-cooling_difference,
                          cooling_to_total=float(cooling_difference/difference)))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare","analyze"))
    parser.add_argument("root",type=Path)
    parser.add_argument("--template",type=Path)
    parser.add_argument("--radiative-only",action="store_true")
    parser.add_argument("--amr",action="store_true")
    parser.add_argument("--zoom-logs",type=Path,nargs=2)
    args=parser.parse_args()
    if args.action=="prepare":
        prepare(args.root, args.template, args.radiative_only, args.amr)
    else:
        summary=analyze(args.root, args.zoom_logs, args.amr)
        with (args.root/"heating.json").open("x") as stream:
            json.dump(summary,stream,indent=2,allow_nan=False)
            stream.write("\n")
