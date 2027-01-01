"""Evaluate the fixed G451 parent region on a common level-12 lattice."""
import json
from pathlib import Path
import re

import h5py
import numpy as np
from scipy import ndimage

from g451_gas_wells import GAMMA, N, RADII, catalogue, links
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import M_PER_KPC, physical_units, expansion_kinematics
from zoom_paired_ages import elapsed_myr, read_info


def domain(parents):
    side = N//256
    if len(np.unique(parents, axis=0)) != len(parents):
        raise ValueError("Duplicate parent cells")
    origin = side * parents.min(axis=0) - max(RADII)
    end = side * (parents.max(axis=0)+1) + max(RADII)
    shape = end - origin
    if origin.min() < 0 or end.max() > N or np.prod(shape) > 60_000_000:
        raise ValueError("The G451 trace must lie inside one compact, unwrapped volume")
    trace = np.zeros(shape, dtype=bool)
    for site in parents*side-origin:
        trace[tuple(slice(i, i+side) for i in site)] = True
    if trace.sum() != len(parents)*side**3:
        raise ValueError("Incomplete G451 selection")
    return origin, trace


def accumulate(field, xyz, level, gas, gravity):
    """Volume averages of density, momentum, thermal/kinetic energy, potential and force."""
    if not np.isfinite(gas).all() or not np.isfinite(gravity).all() or (gas[:, 0] <= 0).any():
        raise ValueError("Invalid native fluid or force")
    kinetics = .5*np.sum(gas[:, 1:4]**2, axis=1) / gas[:, 0]
    internal = gas[:, 4]-kinetics
    if (internal <= 0).any():
        raise ValueError("Nonpositive thermal energy")
    values = np.column_stack((gas[:, :4], internal, kinetics, gravity, np.ones(len(xyz))))
    np.add.at(field, tuple(xyz.T), values * 8.**(12-level))


def load(snapshot, branch, origin, shape):
    info = read_info(snapshot.with_name("info_"+snapshot.stem[-5:]+".txt"))
    run = snapshot.parents[1]
    summary = json.loads((run/"summary.json").read_text())
    if summary["model"] != branch or summary["checkpoint_bytes"] != snapshot.stat().st_size:
        raise ValueError("Wrong model or checkpoint size")
    gamma, = re.findall(r"(?im)^\s*gamma\s*=\s*([-.+0-9ed]+)", (run/"effective.nml").read_text())
    np.testing.assert_allclose(float(gamma.lower().replace("d", "e")), GAMMA, rtol=1.e-12, atol=0)
    array = np.zeros((*shape, 11))
    with h5py.File(snapshot) as f:
        h = f["header"].attrs
        def attr(key):
            return np.asarray(h[key]).item()
        epoch, h0, om, ob, box = [attr(k) for k in ("aexp", "h0", "omega_m", "omega_b", "boxlen_ini")]
        np.testing.assert_allclose([epoch, epoch, h0, om], [summary["aexp"], info["aexp"], info["H0"],
                                                         info["omega_m"]], rtol=1.e-12, atol=0)
        np.testing.assert_allclose([box, h0, om, ob], [25., 67.36, .315 if branch=="l" else .0493017,
                                                       .0493017], rtol=1.e-6, atol=0)
        if (attr("nstep_coarse") != summary["step"] or summary["step"] != info["nstep_coarse"]
                or (attr("levelmin"), attr("nlevelmax"), attr("nboundary"), attr("boxlen")) != (8,20,0,1)
                or np.asarray(h.get("qumond_force_enabled", 0)).item() != int(branch == "q")):
            raise ValueError("Unexpected snapshot or gravity settings")
        if branch == "q" and (attr("qumond_sync_schema"), attr("qumond_source_mode"),
                              attr("qumond_source_generation")) != (2, 127, summary["step"]):
            raise ValueError("QUMOND is not synchronized")
        cosmo = (epoch, h0, om, info["omega_l"], info["omega_k"])
        H, bg = expansion_kinematics(*cosmo)
        units = physical_units(snapshot, epoch, box, h0, om)
        meta = dict(model=branch, synchronized=branch=="q", aexp=epoch, redshift=1/epoch-1,
                    h0=h0, omega_m=om, omega_b=ob, omega_l=cosmo[3], omega_k=cosmo[4],
                    step=summary["step"], Myr_since_z99=elapsed_myr(*cosmo), box_kpc=units.box_kpc,
                    H_kms_kpc=H, background_inward_m_s2_kpc=bg, snapshot=str(snapshot),
                    velocity_unit_kms=units.box_kpc*M_PER_KPC/units.time_seconds/1.e3,
                    active_stars=summary["active_stars"], births=summary["cumulative_births"],
                    sinks=summary["sinks"], native_leaf_counts={})
        for level in range(12, 21):
            key = f"level_{level}"
            if key not in f["amr"]:
                continue
            mesh, gas, gravity = (f[group][key] for group in ("amr", "hydro", "gravity"))
            count = 0
            for first in range(0, len(mesh["xg_1"]), 32768):
                octs = slice(first, first+32768)
                sl = slice(8*first, 8*(first+32768))
                flags = mesh["son_flag"][sl]
                if not np.isin(flags, [0, 1]).all():
                    raise ValueError("Unexpected AMR flag")
                leaf = np.flatnonzero(flags == 0)
                centres = np.column_stack([mesh[f"xg_{i}"][octs] for i in (1, 2, 3)])
                parent = grid_parent_coordinates(centres, level)
                points = (2*parent[leaf//8]+CHILD_BITS[leaf%8]) >> (level-12)
                index = points-origin
                inside = np.all((index >= 0) & (index < shape), axis=1)
                selected = leaf[inside]
                if not len(selected):
                    continue
                state = np.column_stack([gas[f"uold_{i}"][sl][selected] for i in range(1,6)])
                forces = np.column_stack([gravity[key_name][sl][selected]
                                          for key_name in ("phi", "f_1", "f_2", "f_3")])
                accumulate(array, index[inside], level, state, forces)
                count += len(selected)
            meta["native_leaf_counts"][level] = count
    if not np.isin(array[..., 10], (0., 1.)).all() or not (array[..., 10] == 1).any():
        raise ValueError("Partial, duplicated or absent AMR coverage")
    return array, meta


def main():
    cells = np.genfromtxt("parent_cells.csv.gz", delimiter=",", names=True)
    if len(cells) != 2015:
        raise ValueError("Incomplete parent registration")
    origin, trace = domain(np.column_stack([cells[key] for key in ("ix", "iy", "iz")]).astype(int))
    samples, tracks, pairs, footprints = {}, {}, {}, {}
    sequence = {m: [] for m in ("l", "q")}
    for row in Path("snapshots.txt").read_text().splitlines():
        stage, branch, name = row.split()
        if branch not in sequence or branch in samples.get(stage, {}):
            raise ValueError("Repeated or unknown gravity model")
        fields, meta = load(Path(name), branch, origin, trace.shape)
        result = catalogue(fields, origin, trace, meta)
        complete = ndimage.minimum_filter(fields[..., 10] == 1, size=2*max(RADII)+1,
                                          mode="constant", cval=0)
        footprints[stage, branch] = complete[trace]
        result["counts"]["both_radii_searchable_cells"] = int(footprints[stage, branch].sum())
        for item in result["peaks"]:
            if complete[tuple(np.asarray(item["cell_xyz"])-origin)] != (item["status"] != "insufficient_coverage"):
                raise ValueError("Peak coverage does not match the search footprint")
        del complete
        del fields
        sequence[branch].append(stage)
        samples.setdefault(stage, {})[branch] = result
        print(stage, branch, result["counts"], flush=True)
    for branch, stages in sequence.items():
        tracks[branch] = {a+"-"+b: links(samples[a][branch], samples[b][branch])
                          for a, b in zip(stages, stages[1:])}
        for a, b in zip(stages, stages[1:]):
            tracks[branch][a+"-"+b]["common_fixed_cells"] = int(
                (footprints[a, branch] & footprints[b, branch]).sum())
    for stage, rows in samples.items():
        if set(rows) == {"l", "q"}:
            pairs[stage] = links(rows["l"], rows["q"], simultaneous=True)
            common = np.zeros_like(trace)
            common[trace] = footprints[stage, "l"] & footprints[stage, "q"]
            pairs[stage]["common_fixed_cells"] = int(common.sum())
            pairs[stage]["common_footprint_counts"] = {}
            for branch, data in rows.items():
                valid = [row for row in data["peaks"] if common[tuple(np.asarray(row["cell_xyz"])-origin)]]
                pairs[stage]["common_footprint_counts"][branch] = dict(
                    peaks=len(valid), candidates=sum(row["status"] == "candidate" for row in valid))
    output = dict(samples=samples, consecutive=tracks, equal_epoch=pairs,
                  scope="Finite-volume candidates at sampled epochs. Saved LCDM gravity can lag the gas.")
    Path("measurements.json").write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
