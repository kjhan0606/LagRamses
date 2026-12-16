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


def prepare(root, template):
    base = template.read_text()
    for physics in PHYSICS:
        radiative = physics == "radiative"
        folder = root / physics
        ic = folder / "ic4"
        ic.mkdir(parents=True)
        zero = np.zeros((16,16,16))
        phase = 2*np.pi*(np.arange(16)+.5)/16
        density = np.broadcast_to(1e-5*np.cos(phase), zero.shape)
        # GRAFIC temperature inputs are fractional corrections to the
        # initialization temperature, which differs when cooling is disabled.
        fallback = 1.356e-2 / float(np.float32(INITIAL_A))**2
        correction = 0. if radiative else TEMPERATURE_OVER_MU_K / fallback - 1
        for field, data in (("deltab",density),("velbx",zero),("velby",zero),("velbz",zero),
                            ("tempb",zero+correction)):
            store(ic / f"ic_{field}", data, .0493017, scale_factor=INITIAL_A)
        for key, (steps, _) in STEPS.items():
            case = folder / key
            case.mkdir()
            text = base.format(level=4, cap=5, ngrid=8192, vector="0.,0.,0.")
            text = text.replace(" nstepmax=0", f" nstepmax={steps}")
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


def homogeneous(case, steps, timestep, radiative):
    log = (case / "run.log").read_text()
    end = records(log,"RAR_QUMOND_EVOLVE_END_V1",5)
    start = inventory(log, "before_stellar_transport")
    if len(end) != steps or len(start) != steps:
        raise ValueError(f"Missing completed gas intervals in {case}")
    np.testing.assert_allclose(end[:,3], timestep, atol=1e-12, rtol=0.)
    np.testing.assert_allclose(start[:,3], start[0,3], atol=0., rtol=1e-12)
    if np.max(abs(start[:,4:7])) > 1e-16:
        raise ValueError(f"Homogeneous gas acquired nonzero momentum in {case}")
    if radiative:
        before, after, net = cooling_ledger(log)
        base = before[:,3] == 4
        initial = before[base][0,9]
        final = after[base][-1,9]
    else:
        if inventory(log, "after_cooling", 2).size:
            raise ValueError("Adiabatic control has radiative updates")
        initial, final = start[[0,-1],7]
        net = 0.
    return dict(steps=steps, timestep=timestep, final_time=float(end[-1,2]),
                final_a=float(start[-1,1]), mass=float(start[0,3]),
                initial_energy=float(initial), final_energy=float(final), cooling_change=net,
                noncooling_change=float(final - initial - net))


def zoom(log_path):
    log = log_path.read_text()
    before, after, cooling = cooling_ledger(log)
    energy = inventory(log, "after_native_birth")[-1,7]
    initial = inventory(log, "before_native_return")[0,7]
    return dict(rows=len(after), cooling=float(cooling), final_energy=float(energy),
                first_precooling_energy=float(initial), first_a=float(before[0,2]),
                final_a=float(after[-1,2]))


def analyze(root, zoom_paths):
    products = {label:{key:homogeneous(root/label/key,steps,dt,label=="radiative")
                      for key,(steps,dt) in STEPS.items()} for label in PHYSICS}
    all_cases = [case for group in products.values() for case in group.values()]
    for key, tolerance in (("final_time",1e-11),("final_a",1e-12)):
        values = [row[key] for row in all_cases]
        np.testing.assert_allclose(values, values[0], rtol=0., atol=tolerance)
    per_mass = [row["initial_energy"]/row["mass"] for row in all_cases]
    np.testing.assert_allclose(per_mass,per_mass[0],rtol=1.e-8,atol=0.)
    deviations = [
        (key,physics,
         float(np.log(row["final_energy"]/products[physics]["fine"]["final_energy"])))
        for physics,cases in products.items() for key,row in cases.items()
    ]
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
    parser.add_argument("--zoom-logs",type=Path,nargs=2)
    args=parser.parse_args()
    if args.action=="prepare":
        prepare(args.root,args.template)
    else:
        summary=analyze(args.root,args.zoom_logs)
        with (args.root/"heating.json").open("x") as stream:
            json.dump(summary,stream,indent=2,allow_nan=False)
            stream.write("\n")
