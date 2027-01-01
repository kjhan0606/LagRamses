"""Count dense, cool cells before applying the Group 451 birth mask.

This is an Eulerian check at saved times. It cannot recover gas that would
have cooled or collapsed at a finer spatial resolution outside the zoom.
"""
import json
from pathlib import Path

import h5py
import numpy as np

import g451_birth_conditions as birth
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates


ZONES = ("outside_untagged", "outside_tagged", "inside_untagged", "inside_tagged")


def checks(level, tracer, density, temperature, threshold, minimum):
    """Evaluate the cuts before drawing any random numbers."""
    dense = density > threshold
    candidate = dense & (temperature <= 2.e4)
    mass = density >= minimum
    tag = tracer > .5
    fine = level >= 20
    return dict(dense=dense, cool_and_dense=candidate, sufficient_mass=candidate & mass,
                only_tracer_veto=candidate & mass & fine & ~tag,
                only_level_veto=candidate & mass & tag & (level < 20),
                both_veto=candidate & mass & ~tag & (level < 20),
                eligible=candidate & mass & tag & fine)


def test():
    # Equality passes the temperature and event mass cuts only.
    d = np.array([1., 2., 2., 2., 1.5])
    t = np.array([1., 2.e4, 2.e4, 2.e4+1, 1.])
    x = np.array([1., 1., .5, 1., 1.])
    for level in (19, 20):
        flags = checks(level, x, d, t, 1., 2.)
        ref = birth.eligibility(level, x > .5, d, t, 1., 2., 20)
        np.testing.assert_array_equal(flags["eligible"], np.logical_and.reduce(list(ref.values())))
        assert [int(a.sum()) for a in flags.values()] == (
            [4, 3, 2, 0, 1, 1, 0] if level == 19 else [4, 3, 2, 1, 0, 0, 1])


class BirthCoverage:
    """Accumulate the tested birth conditions during an existing native scan."""

    def __init__(self, path, model, header, finest_ic_level):
        cfg = birth.fields(path.parents[1] / "effective.nml")
        # A missing T2_star uses the zero default in the production build.
        cfg.setdefault("t2_star", "0")
        values = [float(cfg[key].replace("d", "e")) for key in (
            "n_star", "del_star", "m_star", "f_w", "gamma", "t2_star",
            "rar_birth_level", "rar_birth_cut", "eps_star")]
        np.testing.assert_allclose(values, [1., 200., .1, 0., 5/3, 0., 20, .5, .01],
                                   rtol=1.e-13, atol=0)
        mode = {"l": "rar_adaptive_birth", "q": "rar_composite_birth"}[model]
        assert cfg["sf_virial"] == cfg["pressure_fix"] == ".false."
        assert cfg["rar_early_gas_refine"] == cfg[mode] == ".true."
        meta = birth.fields(path.with_name("info_" + path.stem[-5:] + ".txt"), {"unit_l", "unit_t", "unit_d"})
        ul, ut, ud = (float(meta[key].replace("d", "e")) for key in ("unit_l", "unit_t", "unit_d"))
        self.nunit = ud * birth.X / birth.MH
        self.tunit = (values[4] - 1) * birth.MH / birth.KB * (ul / ut)**2
        self.aexp, ob, self.om, self.sph = (np.asarray(header[key]).item() for key in (
            "aexp", "omega_b", "omega_m", "mass_sph"))
        self.ob = ob
        np.testing.assert_allclose(self.sph, ob / self.om * 8.**(-finest_ic_level), rtol=1.e-7, atol=0)
        self.nbar = ob / self.om * self.nunit
        self.limit = max(values[0], values[1] * self.nbar)
        self.minimum_gas_code = 2 * values[2] * self.sph * (1 + values[3])
        empty = np.empty(0)
        names = checks(20, empty, empty, empty, 0., 0.).keys()
        self.bins = [dict(leaves=0, volume=0., mass_code=0., peak=None,
                          counts=dict.fromkeys(names, 0)) for _ in ZONES]

    def add(self, level, coord, inside, density, tracer, gas, section, leaf_indices):
        group = inside.astype(np.int8) * 2 + (tracer > .5)
        threshold = self.limit / self.nunit
        dense = density > threshold
        any_dense = dense.any()
        if any_dense:
            ids = leaf_indices[dense]
            d = density[dense]
            energy = gas["uold_5"][section][ids] / d
            energy -= .5 * sum((gas[f"uold_{j}"][section][ids] / d)**2 for j in (2, 3, 4))
            assert np.all(np.isfinite(energy) & (energy > 0))
            # Only dense cells need the temperature test. Parent cells and
            # diffuse leaves cannot contribute to any of the later counts.
            masks = checks(level, tracer[dense], d, energy * self.tunit,
                           threshold, self.minimum_gas_code * 8**level)
            dense_groups = group[dense]
        for index, row in enumerate(self.bins):
            sel = np.flatnonzero(group == index)
            if not sel.size:
                continue
            volume = 8.**(-level)
            row["leaves"] += len(sel)
            row["volume"] += len(sel) * volume
            row["mass_code"] += float(density[sel].sum() * volume)
            j = sel[density[sel].argmax()]
            peak = float(density[j] * self.nunit)
            if row["peak"] is None or peak > row["peak"]["nh_cm3"]:
                row["peak"] = dict(nh_cm3=peak, ratio_to_threshold=peak / self.limit, level=level,
                                   tracer=float(tracer[j]), xyz_box=((coord[j] + .5) / 2**level).tolist())
            if any_dense:
                for name, mask in masks.items():
                    row["counts"][name] += int(np.count_nonzero(mask & (dense_groups == index)))

    def report(self, summary, fixed_cells):
        assert sum(row["leaves"] for row in self.bins) == summary["leaves"]
        assert sum(row["leaves"] for row in self.bins[1::2]) == summary["tagged_leaves"]
        assert sum(row["volume"] for row in self.bins) == 1.
        assert sum(row["volume"] for row in self.bins[2:]) == fixed_cells / 256**3
        np.testing.assert_allclose(sum(row["mass_code"] for row in self.bins),
                                   summary["gas_mass_box"], rtol=1.e-11, atol=0)
        counts = {name: sum(row["counts"][name] for row in self.bins) for name in self.bins[0]["counts"]}
        assert counts["sufficient_mass"] == sum(counts[name] for name in (
            "only_tracer_veto", "only_level_veto", "both_veto", "eligible"))
        return dict(redshift=1 / self.aexp - 1, model=summary["model"], step=summary["step"],
                    nism_cm3=self.limit, nbar_cm3=self.nbar, leaves=summary["leaves"],
                    cuts=counts, zones=dict(zip(ZONES, self.bins)))


def inspect(path, m, ref, expected_mean, lookup):
    run = path.parents[1]
    birth.check_binary(run, m)
    summary = json.loads((run / "summary.json").read_text())
    assert summary["model"] == m and summary["step"] == ref["step"]
    assert summary["checkpoint_bytes"] == path.stat().st_size
    with h5py.File(path,"r") as f:
        h = f["header"].attrs
        assert [h[k].item() for k in ("levelmin","nlevelmax","nboundary","boxlen",
                "nstep_coarse")] == [8,20,0,1,ref["step"]]
        coverage = BirthCoverage(path, m, h, 12)
        np.testing.assert_allclose([coverage.aexp, coverage.nbar, coverage.limit, coverage.sph],
            [ref["aexp"],ref["nbar_cm3"],ref["nism_cm3"],ref["mass_sph_code"]],rtol=1.e-12,atol=0)
        for level in range(8,21):
            key = f"level_{level}"
            if key not in f["amr"]:
                continue
            mesh, gas = f["amr"][key], f["hydro"][key]
            for i in range(0,len(mesh["xg_1"]),32768):
                sl = slice(8*i, 8*(i+32768))
                flag = mesh["son_flag"][sl]
                assert ((flag==0)|(flag==1)).all()
                idx = np.flatnonzero(flag==0)
                if not len(idx):
                    continue
                xyz = np.column_stack([mesh[f"xg_{j}"][i:i+32768] for j in (1,2,3)])
                coord = 2*grid_parent_coordinates(xyz,level)[idx//8] + CHILD_BITS[idx%8]
                inside = lookup[tuple((coord >> (level-8)).T)] > 0
                d = gas["uold_1"][sl][idx]
                tag = gas["uold_19" if m=="q" else "uold_18"][sl][idx]/d
                assert np.all(np.isfinite(d) & (d>0) & (tag>=-1e-7) & (tag<=1+1e-7))
                coverage.add(level, coord, inside, d, tag, gas, sl, idx)
    report = coverage.report(summary, 2015)
    bins = coverage.bins
    np.testing.assert_allclose(sum(b["mass_code"] for b in bins[2:])*256**3/2015*coverage.om/coverage.ob,
                               expected_mean,rtol=1e-11,atol=0)
    selected = [b for b in bins[1::2] if b["leaves"]]
    np.testing.assert_allclose(max(b["peak"]["nh_cm3"] for b in selected),
                               ref["peak_sf_nh_cm3"],rtol=1e-12,atol=0)
    assert sum(b["counts"]["dense"] for b in selected) == ref["tagged_cuts"]["dense"]
    assert report["cuts"]["eligible"] == ref["tagged_cuts"]["all_cuts"]
    return report


def main():
    from g451_thermal import selection

    birth.test()
    test()
    lookup = selection()
    earlier = json.loads(Path("region_history.json").read_text())
    cond = json.loads(Path("conditions.json").read_text())
    newest = json.loads(Path("report.json").read_text())
    assert newest["scope"] == "q_only" and newest["stage"] == "step621"
    cond["step621"] = json.loads(Path("measurements.json").read_text())["conditions"]
    data = {}
    for line in Path("snapshots.txt").read_text().splitlines():
        stage,l,q = line.split()
        assert (l == "q_only") == (stage=="step621")
        data[stage] = {}
        for m,path in (("l",l),("q",q)):
            if path == "q_only":
                continue
            region = (earlier[stage]["models"][m]["regions"] if stage in earlier
                      else newest["models"][m])
            result = inspect(Path(path),m,cond[stage][m],region["full"]["density_over_mean"],lookup)
            data[stage][m] = result
            print(stage,m,result["cuts"],flush=True)
    assert list(data) == ["epoch","resume","extend","step621"] and sum(map(len,data.values()))==7
    Path("coverage.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
