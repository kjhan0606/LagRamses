"""Read verified QUMOND gas and audit the rejected LCDM endpoint separately."""
import collections
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing
from pathlib import Path
import re
import sys

import h5py
import numpy as np

from g451_birth_conditions import measure as conditions
from g451_centre_rings import centred_profiles
from g451_region_history import measure, stats
from g451_rotation_extent import snapshot_rate, streaming_intervals


def qumond(run, old):
    table = np.genfromtxt("parent_cells.csv.gz", delimiter=",", names=True)
    cell = np.column_stack([table[k] for k in ("ix", "iy", "iz")]).astype(int)
    ids = table["parent_id"].astype(np.int64)
    masks = dict(full=np.ones(len(ids), dtype=bool), intersection=table["intersection"] == 1)
    assert len(ids) == 2015 and masks["intersection"].sum() == 175
    assert np.all(np.diff(ids) > 0) and np.all((cell >= 0) & (cell < 256))
    lookup = np.full((256,)*3, -1, dtype=np.int32)
    lookup[tuple(cell.T)] = np.arange(len(ids))
    summary = json.loads((run/"summary.json").read_text())
    path = run/"output_00005/data_00005.h5"
    assert summary["checkpoint_bytes"] == path.stat().st_size
    mass, tag, state = measure(path, "q", ids, masks, lookup)
    state["sinks"] = summary["sinks"]
    state["tagged_leaves_by_level"] = {str(k): v for k, v in state["tagged_leaves_by_level"].items()}
    previous = np.genfromtxt("step621.csv.gz", delimiter=",", names=True)
    np.testing.assert_array_equal(previous["parent_id"], ids)
    state["regions"] = {}
    for name, selection in masks.items():
        state["regions"][name] = stats(mass[selection], table["q_initial"][selection],
                                          previous["q_step621"][selection])
        state["regions"][name]["tagged_mass_fraction"] = float(tag[selection].sum()/mass[selection].sum())
    state["conditions"] = conditions(path, "q", state)
    frames = centred_profiles(path, "q", {"q": state}, own_only=True)
    rate = snapshot_rate(path, state)
    covers = {label: streaming_intervals(row["rings"], hubble_kms_per_kpc=rate)
              for label, row in frames["profiles"].items()}
    old_frames = old["centre_rings"]["q"]
    old_tag = old_frames["profiles"][old_frames["selections"]["tag"]]
    prior = old["spheres"]["q"]
    if not np.isclose(prior["epoch"], old["conditions"]["q"]["aexp"], rtol=1e-12, atol=0):
        raise ValueError("Previous gas rings and expansion data refer to different epochs")
    previous_rate = prior["H_kms_per_kpc"]
    return dict(snapshot=str(path), state=state, frames=frames, rotation=covers,
                radial_velocity_frame="proper", hubble_kms_per_kpc=rate, previous_hubble_kms_per_kpc=previous_rate,
                previous_tagged_peak_rotation=streaming_intervals(old_tag["rings"], hubble_kms_per_kpc=previous_rate))


def hllc_diagnostic(run):
    pattern = re.compile(r'godunov\+sync lev=\s*(\d+)\s+eint_min=\s*(\S+)\s+neg=\s*(\d+)\s+d=\s*(\S+)\s+v=\s*(\S+)\s+(\S+)\s+(\S+)')
    per_level = collections.defaultdict(lambda: dict(reports=0, counted_cells=0, min_energy=0., max_abs_over_kinetic=0.))
    events = {}
    rank0_first = None
    for log in sorted(run.glob("rank_*.log")):
        events[log.name] = 0
        coarse = None
        with log.open() as lines:
            for line in lines:
                if "Fine step=" in line:
                    coarse = line.strip()
                match = pattern.search(line)
                if match:
                    level, energy, count, density, *velocity = match.groups()
                    energy, density = float(energy), float(density)
                    kinetic = .5*density*sum(float(u)**2 for u in velocity)
                    assert energy < 0 < kinetic
                    events[log.name] += 1
                    row = per_level[int(level)]
                    row["reports"] += 1
                    row["counted_cells"] += int(count)
                    row["min_energy"] = min(row["min_energy"],energy)
                    row["max_abs_over_kinetic"] = max(row["max_abs_over_kinetic"],abs(energy)/kinetic)
                    if log.name == "rank_0.log" and rank0_first is None:
                        rank0_first = dict(previous_update=coarse, message=line.strip())
    assert sum(events.values()) > 0 and rank0_first is not None
    # The writer completed. Check the saved leaf variables independently
    # of the transient Godunov diagnostics.
    dump = run/"output_00005/data_00005.h5"
    levels = {}
    with h5py.File(dump,"r") as f:
        h = f["header"].attrs
        assert abs(h["aexp"].item() - .025) < 1e-12 and h["ncpu"].item() == 8
        assert h["levelmin"].item() == 8 and h["nstep_coarse"].item() == 1020
        assert not {"mhd_ct_layout","cosmic_ray_values","dust_energy_field_index"}.intersection(h)
        for number in range(8,21):
            key = f"level_{number}"
            if key not in f["hydro"]:
                continue
            gas,mesh=f["hydro"][key],f["amr"][key]
            flags=mesh["son_flag"]
            count, neg, negative_tag = 0, 0, 0
            minimum = np.inf
            for i in range(0,len(flags),262144):
                sl=slice(i,i+262144)
                leaf=flags[sl]==0
                if not leaf.any():
                    continue
                d,px,py,pz,energy,tag=(gas[f"uold_{j}"][sl][leaf] for j in (1,2,3,4,5,18))
                assert np.all(np.isfinite(d) & (d>0))
                thermal=energy-.5*d*((px/d)**2+(py/d)**2+(pz/d)**2)
                assert np.isfinite(thermal).all()
                rejected=thermal<=0
                minimum=min(minimum,float(thermal.min()))
                count+=len(d)
                neg+=int(rejected.sum())
                negative_tag+=int(np.count_nonzero(rejected & (tag>.5*d)))
            if count:
                levels[number]=dict(leaves=count,minimum_raw_thermal=minimum,
                                    nonpositive_leaves=neg,nonpositive_tagged_leaves=negative_tag)
    return dict(scope="Rejected HLLC outcome. Repeated log diagnostics and saved leaf energies.",
                per_rank=events, per_level=dict(per_level), first_rank_zero_event=rank0_first,
                saved_snapshot=str(dump), saved_profiles=levels)


def main():
    q_run, l_run = map(Path, sys.argv[1:])
    previous = json.loads(Path("step621_measurements.json").read_text())

    # The two jobs open different checkpoints and write no shared files.
    context = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=2, mp_context=context) as executor:
        q_state = executor.submit(qumond, q_run, previous)
        l_state = executor.submit(hllc_diagnostic, l_run)
        results = {"qumond": q_state.result(), "rejected_lcdm": l_state.result()}
    Path("result.json").write_text(json.dumps(results, allow_nan=False, indent=2) + "\n")


if __name__=="__main__":
    main()
