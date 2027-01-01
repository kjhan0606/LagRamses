"""Check the non-virial stellar birth criteria at saved G451 epochs.

The production CPU routine tests total density with the cooling module's X.
The separately evolved hydrogen field is only a check on the earlier analysis.
No sampling of a Poisson process, time integration or particle creation here.
"""
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

from ramses_snapshot_units import MSUN_G, physical_units


# Production 05719088, amr/{units,constants}, hydro/cooling_module and
# patch/lagRamses/{star_formation.kjhan,amr_parameters.jaehyun}.
X, MH, KB, RHOC = .76, 1.660539e-24, 1.380649e-16, 1.88e-29
BINARY = {
    "l": "7aadcfd06a9c0c3928763db5bfb29e25ab0ff6dd71f44849476b85be247e2104",
    "q": "4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9",
}


def fields(path, include=None):
    result = {}
    for line in path.read_text().splitlines():
        line = line.split("!")[0]
        if line.count("=") == 1:
            key, value = [s.strip().lower() for s in line.split("=")]
            if include is not None and key not in include:
                continue
            if key in result:
                raise ValueError(f"Duplicate {key} in {path}")
            result[key] = value.rstrip(",")
    return result


def eligibility(level, tag, density, temp, threshold, limit, floor):
    # Density is a strict cut. Equality passes the temperature and mass cuts.
    return dict(dense=tag & (density > threshold), cool=tag & (temp <= 2e4),
                birth_level=tag & (level >= floor), enough_mass=tag & (density >= limit))


def test():
    d = np.array([1., 2., 2., 4., 4.])
    t = np.array([0., 2e4, 2e4+1, 0., 0.])
    tag = np.array([1., 1., 1., .5, .49]) > .5
    for level in (19, 20):
        groups = eligibility(level, tag, d, t, 1., 2., 20)
        np.testing.assert_array_equal(groups["dense"], [False, True, True, False, False])
        np.testing.assert_array_equal(np.logical_and.reduce(list(groups.values())),
                                      [False, level == 20, False, False, False])


def check_binary(run, model):
    """Require the audited solver and restart policy for each G451 epoch."""
    if run.name.startswith(("g451_z24_", "g451_z19_", "g451_z14_", "g451_z9_", "g451_z7_", "g451_z4_",
                            "g451_z3_", "g451_z2_", "g451_z1_", "g451_z0_")):
        from g451_rank_epoch import verify_output
        return verify_output(run, model)
    sha = hashlib.sha256((run/"ramses_final3d").read_bytes()).hexdigest()
    if run.name.startswith("g451_z29_"):
        from g451_rank_epoch import LAYOUT, verify_output
        if sha == LAYOUT[model][1]:
            return verify_output(run, model)
    if sha == BINARY[model]:
        return
    if model == "l" and run.name.startswith("g451_z39_l_"):
        from g451_rank_epoch import verify_l32_z39
        return verify_l32_z39(run)
    if model=='q' and run.name.startswith('g451_z39_q_'):
        from g451_rank_epoch import verify_recovered_q39
        return verify_recovered_q39(run)
    if model != "q" or not run.name.startswith("g451_z29_q_"):
        raise ValueError("Unexpected production binary")
    from g451_remap_restart import TRIAL, SWITCHES, RUNTIME, digest, audit
    if sha != TRIAL or digest(run/"zoom_hydro_runtime.sh") != RUNTIME:
        raise ValueError("Unrecognised QUMOND remap build")
    choice = json.loads((run/"guess.json").read_text())
    if (choice["sha256"] != sha or choice["switches"] != list(SWITCHES)
            or choice["benchmark"] != 1860437 or Path(choice["parent"]).name != "g451_z39_q_1907888"
            or choice["counts"] != dict.fromkeys(("particles","active_stars","cumulative_births","sinks"),0)):
        raise ValueError("Unverified QUMOND initial guesses")
    measured = audit((run/"rank_0.log").read_text(), choice)
    if measured != json.loads((run/"guess_result.json").read_text()):
        raise ValueError("QUMOND iteration counts or residuals differ from audit")


def measure(snapshot, model, history):
    run = snapshot.parents[1]
    verified = check_binary(run, model)
    if verified is not None:
        assert verified == snapshot
    cfg = fields(run/"effective.nml")
    config = {key: float(cfg[key].replace("d", "e")) for key in (
        "n_star", "del_star", "m_star", "f_w", "t2_star", "eps_star", "gamma",
        "levelmin", "levelmax", "rar_birth_level", "rar_birth_cut", "boxlen")}
    np.testing.assert_allclose(list(config.values()),
                               [1., 200., .1, 0., 0., .01, 5./3, 8, 20, 20, .5, 1],
                               rtol=1.e-13, atol=0)
    birth = "rar_composite_birth" if model == "q" else "rar_adaptive_birth"
    assert cfg[birth] == cfg["rar_early_gas_refine"] == ".true."
    assert cfg["sf_virial"] == cfg["pressure_fix"] == ".false."
    published = json.loads((run/"summary.json").read_text())
    assert published["model"] == model and published["step"] == history["step"]
    info = fields(snapshot.with_name(f"info_{snapshot.stem[-5:]}.txt"),
                  {"unit_d", "unit_l", "unit_t"})
    unit_d, unit_l, unit_t = (float(info[k].replace("d", "e"))
                              for k in ("unit_d", "unit_l", "unit_t"))
    with h5py.File(snapshot, "r") as f:
        hdr = f["header"].attrs
        a, h0, ob, om, width, sph = (np.asarray(hdr[k]).item() for k in
            ("aexp", "h0", "omega_b", "omega_m", "boxlen_ini", "mass_sph"))
        assert [hdr[k].item() for k in ("levelmin", "nlevelmax", "nboundary", "boxlen",
                "nstep_coarse")] == [8, 20, 0, 1, history["step"]]
        np.testing.assert_allclose([a, unit_d], [history["aexp"], om*RHOC*(h0/100)**2/a**3],
                                   rtol=1.e-12, atol=0)
        np.testing.assert_allclose(sph, ob/om/8**12, rtol=1.e-7, atol=0)
        units = physical_units(snapshot, a, width, h0, om)
        nunit = unit_d*X/MH
        tunit = (config["gamma"]-1)*MH/KB*(unit_l/unit_t)**2
        nbar = ob*RHOC*(h0/100)**2/a**3*X/MH
        nism = max(config["n_star"], config["del_star"]*nbar)
        birth_level = int(config["rar_birth_level"])
        mstar = config["m_star"]*sph
        # An integer Poisson draw is reduced if gas removal would exceed half
        # the cell mass. At least one event must survive the integer truncation.
        min_gas = 2*mstar*(1+config["f_w"])
        mass_nh = min_gas*8**birth_level*nunit
        np.testing.assert_allclose(mass_nh, min_gas*units.mass_msun*MSUN_G
                                   /(unit_l/2**birth_level)**3*X/MH, rtol=1.e-12)
        counts = dict(dense=0, cool=0, birth_level=0, enough_mass=0, all_cuts=0)
        tagged, leaves, peak, peak_h, peak_level = {}, 0, 0., 0., 0
        for level in range(8, birth_level+1):
            key = f"level_{level}"
            if key not in f["amr"]:
                continue
            mesh, gas = f["amr"][key], f["hydro"][key]
            tagged[str(level)] = 0
            for start in range(0, len(mesh["son_flag"]), 262144):
                sl = slice(start, start+262144)
                flags = mesh["son_flag"][sl]
                assert ((flags == 0) | (flags == 1)).all()
                leaves += np.count_nonzero(flags == 0)
                rho, target = (gas[f"uold_{i}"][sl] for i in (1, 19 if model == "q" else 18))
                assert (rho > 0).all() and np.isfinite(target/rho).all()
                idx = np.flatnonzero((flags == 0) & (target/rho > config["rar_birth_cut"]))
                if not idx.size:
                    continue
                tagged[str(level)] += idx.size
                d = rho[idx]
                energy = gas["uold_5"][sl][idx]/d
                energy -= .5*sum((gas[f"uold_{i}"][sl][idx]/d)**2 for i in (2, 3, 4))
                assert np.isfinite(energy).all() and (energy > 0).all()
                cuts = eligibility(level, np.ones(len(d), bool), d, energy*tunit,
                                   nism/nunit, min_gas*8**level, birth_level)
                cuts["all_cuts"] = np.logical_and.reduce(list(cuts.values()))
                for name, passed in cuts.items():
                    counts[name] += int(np.count_nonzero(passed))
                if d.max()*nunit > peak:
                    peak, peak_level = float(d.max()*nunit), level
                peak_h = max(peak_h, float(gas["uold_7"][sl][idx].max()*unit_d/1.66e-24))
        assert tagged == history["tagged_leaves_by_level"]
        assert leaves == published["leaves"] and sum(tagged.values()) == published["tagged_leaves"]
        np.testing.assert_allclose(peak_h, history["peaks"]["tag"]["nH_cm3"], rtol=1.e-12)
        finest = max(int(lev) for lev, n in tagged.items() if n)
        return dict(aexp=a, z=1/a-1, step=history["step"], tagged_by_level=tagged,
            finest_tagged_level=finest, finest_tagged_pc=1000*units.box_kpc/2**finest,
            required_level=birth_level, required_cell_pc=1000*units.box_kpc/2**birth_level,
            nbar_cm3=nbar, nism_cm3=nism, mass_sph_code=sph, event_msun=mstar*units.mass_msun,
            required_gas_msun=min_gas*units.mass_msun, required_mass_nh_cm3=mass_nh,
            peak_sf_nh_cm3=peak, peak_sf_level=peak_level, peak_over_mean=peak/nbar,
            peak_over_nism=peak/nism, peak_species_nh_cm3=peak_h, tagged_cuts=counts,
            active_stars=history["active_stars"], cumulative_births=history["births"])


def main():
    test()
    prior = json.loads(Path("region_history.json").read_text())
    results = {}
    for line in Path("snapshots.txt").read_text().splitlines():
        stage, lp, qp = line.split()
        pair = results[stage] = {}
        for model, path in (("l", lp), ("q", qp)):
            row = pair[model] = measure(Path(path), model, prior[stage]["models"][model])
            print(stage, model, row["peak_sf_nh_cm3"], row["nism_cm3"],
                  row["required_mass_nh_cm3"], row["tagged_cuts"], flush=True)
        for name in ("aexp", "event_msun", "nism_cm3", "required_mass_nh_cm3"):
            np.testing.assert_allclose(pair["l"][name], pair["q"][name],
                                       rtol=1.e-10 if name == "aexp" else 1.e-6, atol=0)
    assert list(results) == ["epoch", "resume", "extend"]
    Path("conditions.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
