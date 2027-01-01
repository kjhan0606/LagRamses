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
BASE, FINEST = 8, 20


def parent_levels(cfg, first, aexp, sph, nunit):
    """Gas contribution to refinement of each parent in the two G451 decks."""
    if (first not in (12, 13) or cfg["cooling"] != ".true."
            or cfg.get("q_refine_holdback", ".true.") != ".true."
            or int(cfg.get("nlevel_collapse", "0")) != 0
            or float(cfg.get("dr_proper", "0").replace("d", "e")) != 0):
        raise ValueError("Unexpected G451 cooling or mass refinement policy")
    # read_params shifts m_refine(1) to levelmin. With dr_proper=0 the
    # effective threshold in flag_utils is the input coefficient.
    coeff = []
    for token in cfg["m_refine"].split(","):
        count, _, value = token.rpartition("*")
        coeff.extend([float(value.replace("d", "e"))] * int(count or 1))
    if coeff[first-BASE:FINEST-BASE] != [8.] * (FINEST-first):
        raise ValueError("Unexpected G451 gas refinement threshold")
    levels = {}
    for level in range(first, FINEST):
        held = level > first and aexp < 4.**(1./3) * 2.**(level-FINEST)
        levels[level] = dict(cooling_holdback=held,
                             gas_threshold_nh_cm3=coeff[level-BASE]*sph*8**level*nunit,
                             leaves=0, tagged_leaves=0, peak_tagged_nh_cm3=None,
                             peak_tagged_gas_over_threshold=None,
                             tagged_at_mass_cut=0, untagged_at_mass_cut=0)
    return levels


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


class BirthMassCensus:
    """Compare two event masses on the same cool, dense tracer gas.

    At one epoch the uncapped mass rate is proportional to rho**1.5 * V.
    The weight omits constants common to the whole snapshot. Report only
    fractions, never an absolute rate or the outcome of a Poisson draw.
    """

    names = ("below_level_20", "below_both_floors", "l13_only", "both")

    def __init__(self, first, minimum, mass_msun):
        if (first not in (12, 13) or not 0 < minimum < np.inf or not 0 < mass_msun < np.inf):
            raise ValueError("Expected G451 initial level and positive masses")
        self.first = first
        self.fine = minimum * 8.**(first-13)
        self.mass_msun = mass_msun
        # Rows distinguish tagged gas outside and inside the fixed parent footprint.
        self.cells = np.zeros((2, 4), dtype=np.int64)
        self.mass = np.zeros((2, 4))
        self.weight = np.zeros((2, 4))

    def add(self, level, rho, groups):
        if not BASE <= level <= FINEST or rho.shape != groups.shape or rho.ndim != 1:
            raise ValueError("Unexpected cell level or grouping")
        if not np.all((rho > 0) & np.isfinite(rho)) or not np.isin(groups, (1, 3)).all():
            raise ValueError("Expected only tagged gas with positive finite density")
        mass = rho * 8.**(-level)
        if level == FINEST:
            # The half-cell cap allows an event exactly on the mass boundary.
            category = np.where(mass >= 8*self.fine, 3, np.where(mass >= self.fine, 2, 1))
        else:
            category = np.zeros(len(rho), dtype=np.int64)
        index = 4*(groups//2) + category
        self.cells += np.bincount(index, minlength=8).reshape(2, 4)
        self.mass += np.bincount(index, weights=mass, minlength=8).reshape(2, 4)
        self.weight += np.bincount(index, weights=mass*np.sqrt(rho), minlength=8).reshape(2, 4)

    def report(self, bins):
        def fraction(value, denominator):
            return float(value/denominator) if denominator > 0 else None

        rows = {}
        first_eligible = 3 if self.first == 12 else 2
        for i, zone in enumerate((1, 3)):
            counts = bins[zone]["counts"]
            if (self.cells[i].sum() != counts["cool_and_dense"]
                    or self.cells[i, first_eligible:].sum() != counts["eligible"]):
                raise ValueError("Stellar sampling and native eligibility disagree")
        for name, region in (("outside_tagged", slice(0, 1)), ("inside_tagged", slice(1, 2)),
                             ("all_tagged", slice(None))):
            cells = self.cells[region].sum(axis=0)
            mass = self.mass[region].sum(axis=0) * self.mass_msun
            w = self.weight[region].sum(axis=0)
            if not (np.isfinite(w).all() and np.isfinite(mass).all()):
                raise ValueError("Invalid gas mass or rate weight")
            rows[name] = dict(
                cells=dict(zip(self.names, cells.tolist())),
                gas_msun=dict(zip(self.names, mass.tolist())),
                rate_fraction_of_cool_dense=dict(zip(self.names, [fraction(x, w.sum()) for x in w])),
                rate_fraction_l13_only_among_l13=fraction(w[2], w[2]+w[3]))
        return dict(initial_level=self.first, minimum_gas_msun=dict(
            l12=8*self.fine*self.mass_msun, l13=self.fine*self.mass_msun), regions=rows)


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
        if model == "q" and np.asarray(header["qumond_initial_particle_level"]).item() != finest_ic_level:
            raise ValueError("Wrong initial QUMOND level")
        self.parents = parent_levels(cfg, finest_ic_level, self.aexp, self.sph, self.nunit)
        self.sph_msun = self.sph * ud * ul**3 / birth.MSUN_G
        self.sampling = BirthMassCensus(finest_ic_level, self.minimum_gas_code, self.sph_msun / self.sph)
        # Each box contains 2^60 finest cells. Floating-point volume sums
        # can lose entire L20 cells outside the small target region.
        self.volume_units = [0] * len(ZONES)
        empty = np.empty(0)
        names = checks(20, empty, empty, empty, 0., 0.).keys()
        self.bins = [dict(leaves=0, volume=0., mass_code=0., peak=None,
                          counts=dict.fromkeys(names, 0)) for _ in ZONES]

    def add(self, level, coord, inside, density, tracer, gas, section, leaf_indices):
        if not BASE <= level <= FINEST:
            raise ValueError("Unexpected G451 mesh level")
        if level in self.parents:
            parent = self.parents[level]
            tagged = tracer > .5
            cut = 8. * self.sph * 8**level
            enough = density >= cut
            parent["leaves"] += len(density)
            parent["tagged_leaves"] += int(np.count_nonzero(tagged))
            parent["tagged_at_mass_cut"] += int(np.count_nonzero(enough & tagged))
            parent["untagged_at_mass_cut"] += int(np.count_nonzero(enough & ~tagged))
            if tagged.any():
                peak = float(density.max(where=tagged, initial=0.))
                if peak / cut > (parent["peak_tagged_gas_over_threshold"] or 0.):
                    parent["peak_tagged_gas_over_threshold"] = peak / cut
                    parent["peak_tagged_nh_cm3"] = peak * self.nunit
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
            selected = masks["cool_and_dense"] & (tracer[dense] > .5)
            if selected.any():
                self.sampling.add(level, d[selected], dense_groups[selected])
        for index, row in enumerate(self.bins):
            sel = np.flatnonzero(group == index)
            if not sel.size:
                continue
            volume = 8.**(-level)
            row["leaves"] += len(sel)
            self.volume_units[index] += len(sel) * 8**(FINEST-level)
            row["mass_code"] += float(density[sel].sum() * volume)
            j = sel[density[sel].argmax()]
            peak = float(density[j] * self.nunit)
            if row["peak"] is None or peak > row["peak"]["nh_cm3"]:
                row["peak"] = dict(nh_cm3=peak, ratio_to_threshold=peak / self.limit, level=level,
                                   tracer=float(tracer[j]), xyz_box=((coord[j] + .5) / 2**level).tolist())
            if any_dense:
                for name, mask in masks.items():
                    row["counts"][name] += int(np.count_nonzero(mask & (dense_groups == index)))

    def refinement(self):
        """Leaf statistics at output time, before any inference about mesh flags."""
        return dict(gas_mass_unit_msun=self.sph_msun,
                    parent_gas_threshold_msun=8. * self.sph_msun,
                    birth_mass_floor_nh_cm3=self.minimum_gas_code * 8**FINEST * self.nunit,
                    birth_mass_census=self.sampling.report(self.bins), parents=self.parents)

    def report(self, summary, fixed_cells):
        assert sum(row["leaves"] for row in self.bins) == summary["leaves"]
        assert sum(row["leaves"] for row in self.bins[1::2]) == summary["tagged_leaves"]
        if (sum(self.volume_units) != 8**FINEST or
                sum(self.volume_units[2:]) != int(fixed_cells) * 8**(FINEST-BASE)):
            raise ValueError("Incomplete or overlapping G451 leaf volume")
        for row, units in zip(self.bins, self.volume_units, strict=True):
            row["volume"] = units / 8**FINEST
        np.testing.assert_allclose(sum(row["mass_code"] for row in self.bins),
                                   summary["gas_mass_box"], rtol=1.e-11, atol=0)
        counts = {name: sum(row["counts"][name] for row in self.bins) for name in self.bins[0]["counts"]}
        assert counts["sufficient_mass"] == sum(counts[name] for name in (
            "only_tracer_veto", "only_level_veto", "both_veto", "eligible"))
        return dict(redshift=1 / self.aexp - 1, model=summary["model"], step=summary["step"],
                    nism_cm3=self.limit, nbar_cm3=self.nbar, leaves=summary["leaves"],
                    cuts=counts, zones=dict(zip(ZONES, self.bins)))


def verify_census(report, refinement, model, ref, expected_mean, om, ob):
    """Check the regional census against the independent tagged-cell measurement."""
    if report["model"] != model or report["step"] != ref["step"]:
        raise ValueError("The stellar census is from a different model or step")
    np.testing.assert_allclose(
        [1 / (1 + report["redshift"]), report["nbar_cm3"], report["nism_cm3"],
         refinement["birth_mass_floor_nh_cm3"], .1 * refinement["gas_mass_unit_msun"]],
        [ref["aexp"], ref["nbar_cm3"], ref["nism_cm3"],
         ref["required_mass_nh_cm3"], ref["event_msun"]], rtol=1.e-12, atol=0)
    bins = [report["zones"][key] for key in ZONES]
    np.testing.assert_allclose(sum(b["mass_code"] for b in bins[2:])*256**3/2015*om/ob,
                               expected_mean, rtol=1.e-11, atol=0)
    selected = [b for b in bins[1::2] if b["leaves"]]
    np.testing.assert_allclose(max(b["peak"]["nh_cm3"] for b in selected),
                               ref["peak_sf_nh_cm3"], rtol=1.e-12, atol=0)
    assert sum(b["leaves"] for b in selected) == sum(ref["tagged_by_level"].values())
    assert sum(b["counts"]["dense"] for b in selected) == ref["tagged_cuts"]["dense"]
    assert report["cuts"]["eligible"] == ref["tagged_cuts"]["all_cuts"]


def verify_region(path, model, region, ref):
    """Reuse the region scan after birth.measure has verified the solver and stellar cuts."""
    with h5py.File(path, "r") as f:
        h = f["header"].attrs
        om, ob, sph = (np.asarray(h[key]).item() for key in ("omega_m", "omega_b", "mass_sph"))
    np.testing.assert_allclose(sph, ref["mass_sph_code"], rtol=1.e-12, atol=0)
    verify_census(region["birth_coverage"], region["gas_refinement"], model, ref,
                  region["full"]["density_over_mean"], om, ob)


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
    verify_census(report, coverage.refinement(), m, ref, expected_mean, coverage.om, coverage.ob)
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
