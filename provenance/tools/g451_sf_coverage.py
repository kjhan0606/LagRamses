"""Count dense, cool cells before applying the Group 451 birth mask.

This is an Eulerian check at saved times. It cannot recover gas that would
have cooled or collapsed at a finer spatial resolution outside the zoom.
"""
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

import g451_birth_conditions as birth
from g451_thermal import selection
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


def inspect(path, m, ref, expected_mean, lookup):
    run = path.parents[1]
    assert hashlib.sha256((run/"ramses_final3d").read_bytes()).hexdigest() == birth.BINARY[m]
    cfg = birth.fields(run/"effective.nml")
    values = [float(cfg[k].replace("d","e")) for k in (
        "n_star","del_star","m_star","f_w","gamma","t2_star","rar_birth_level","rar_birth_cut")]
    np.testing.assert_allclose(values, [1.,200.,.1,0.,5/3,0.,20,.5], rtol=1.e-13, atol=0)
    assert cfg["sf_virial"] == cfg["pressure_fix"] == ".false."
    assert cfg["rar_early_gas_refine"] == ".true."
    meta = birth.fields(path.with_name("info_"+path.stem[-5:]+".txt"), {"unit_l","unit_t","unit_d"})
    ul, ut, ud = [float(meta[k].replace("d","e")) for k in ("unit_l","unit_t","unit_d")]
    nunit = ud*birth.X/birth.MH
    tunit = (values[4]-1)*birth.MH/birth.KB*(ul/ut)**2
    summary = json.loads((run/"summary.json").read_text())
    assert summary["model"] == m and summary["step"] == ref["step"]
    assert summary["checkpoint_bytes"] == path.stat().st_size
    names = list(checks(20, np.ones(1), np.ones(1), np.ones(1), 0., 0.))
    bins = [dict(leaves=0, volume=0., mass_code=0., peak=None,
                 counts=dict.fromkeys(names,0)) for _ in ZONES]
    with h5py.File(path,"r") as f:
        h = f["header"].attrs
        assert [h[k].item() for k in ("levelmin","nlevelmax","nboundary","boxlen",
                "nstep_coarse")] == [8,20,0,1,ref["step"]]
        a, ob, om, sph = [h[k].item() for k in ("aexp","omega_b","omega_m","mass_sph")]
        nb = ob/om*nunit
        limit = max(values[0],values[1]*nb)
        np.testing.assert_allclose([a,nb,limit,sph],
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
                group = inside.astype(np.int8)*2 + (tag>.5)
                minimum = 2*values[2]*sph*(1+values[3])*8**level
                # Temperature is relevant only where the density cut passed.
                dense = d > limit/nunit
                temp = np.full(len(d), np.inf)
                if dense.any():
                    ids = idx[dense]
                    u = gas["uold_5"][sl][ids]/d[dense]
                    u -= .5*sum((gas[f"uold_{j}"][sl][ids]/d[dense])**2 for j in (2,3,4))
                    assert np.all(np.isfinite(u) & (u>0))
                    temp[dense] = u*tunit
                masks = checks(level,tag,d,temp,limit/nunit,minimum)
                for k,b in enumerate(bins):
                    sel = np.flatnonzero(group==k)
                    if not len(sel):
                        continue
                    b["leaves"] += len(sel)
                    b["volume"] += len(sel)/8**level
                    b["mass_code"] += float(d[sel].sum()/8**level)
                    j = sel[d[sel].argmax()]
                    peak = float(d[j]*nunit)
                    if b["peak"] is None or peak>b["peak"]["nh_cm3"]:
                        b["peak"] = dict(nh_cm3=peak, ratio_to_threshold=peak/limit, level=level,
                                         tracer=float(tag[j]), xyz_box=((coord[j]+.5)/2**level).tolist())
                    if dense.any():
                        for name,mask in masks.items():
                            b["counts"][name] += int(np.count_nonzero(mask[sel]))
    assert sum(b["leaves"] for b in bins) == summary["leaves"]
    assert sum(b["volume"] for b in bins) == 1.
    assert sum(b["volume"] for b in bins[2:]) == 2015/256**3
    np.testing.assert_allclose(sum(b["mass_code"] for b in bins),summary["gas_mass_box"],rtol=1e-11,atol=0)
    np.testing.assert_allclose(sum(b["mass_code"] for b in bins[2:])*256**3/2015*om/ob,
                               expected_mean,rtol=1e-11,atol=0)
    selected = [b for b in bins[1::2] if b["leaves"]]
    assert sum(b["leaves"] for b in selected) == summary["tagged_leaves"]
    np.testing.assert_allclose(max(b["peak"]["nh_cm3"] for b in selected),
                               ref["peak_sf_nh_cm3"],rtol=1e-12,atol=0)
    assert sum(b["counts"]["dense"] for b in selected) == ref["tagged_cuts"]["dense"]
    total = {key:sum(b["counts"][key] for b in bins) for key in names}
    assert total["eligible"] == ref["tagged_cuts"]["all_cuts"]
    assert total["sufficient_mass"] == sum(total[n] for n in names[3:])
    return dict(redshift=1/a-1, model=m, step=summary["step"], nism_cm3=limit, nbar_cm3=nb,
                leaves=summary["leaves"], cuts=total, zones=dict(zip(ZONES,bins)))


def main():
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
