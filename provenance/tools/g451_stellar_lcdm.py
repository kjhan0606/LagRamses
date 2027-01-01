"""Compare Philox births before and after a CDM plus gas restart on eight ranks."""
import json
from pathlib import Path
import sys
import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g451_stellar_ranks import align, grids, metric, records, star_table
from g451_live_header import counts


def audit(arm, first, last):
    logs = [(Path(arm)/f"rank_{j}.log").read_text() for j in range(8)]
    def rows(key, width):
        return np.asarray([row for log in logs for row in records(log, "RAR_"+key, width)])
    born = rows("STELLAR_BIRTH_V1", 13)
    assert np.isin(born[:, 0], range(first, last)).all()
    assert (born[:, 6] > 0).all() and len(set(born[:, 3])) == len(born)
    np.testing.assert_allclose(born[:, 6], (born[:, 7]-born[:, 8])*born[:, 5], rtol=1e-9)
    updates = rows("STELLAR_COMMIT_V1", 28)
    elements = rows("STELLAR_ELEMENT_V1", 9).reshape(len(updates), 11, 9)
    np.testing.assert_array_equal(elements[:, :, :5], np.repeat(updates[:, None, :5], 11, axis=1))
    np.testing.assert_array_equal(elements[:, :, 5], np.tile(np.arange(1,12), (len(updates),1)))
    np.testing.assert_allclose(elements[:, :, 7], elements[:, :, 8], atol=1e-25, rtol=1e-8)
    np.testing.assert_allclose(elements[:, :, 8], updates[:, 16:27], atol=1e-25, rtol=1e-12)
    np.testing.assert_allclose(updates[:, 6], updates[:, 10], atol=1e-18, rtol=1e-8)
    assert (updates[:, 10] > 0).any()
    events = rows("AGN_LOCATION_V1", 23)
    np.testing.assert_allclose(events[:, 16].sum(), events[:, 22].sum(), rtol=1e-8, atol=1e-24)
    bh = [json.loads(line) for line in (Path(arm)/"agn_coarse_state_v1.jsonl").read_text().splitlines()]
    assert [s["nstep_coarse"] for s in bh] == list(range(first+int(first>0), last+1))
    assert all(s["sink_id"] == 1 and s["mass_msun"] > 0 for s in bh)
    return dict(births=[int(sum(born[:,0]==k)) for k in range(first,last)],
                updates=len(updates), element_checks=len(updates)*11,
                agn_events=len(events), bh_msun=[s["mass_msun"] for s in bh]), born[born[:,3].argsort()]


def main(root, report, diagnostic=False):
    dirs = [root/"continuous/output_00001", root/"continuous/output_00002", root/"resume/output_00002"]
    states = list(map(counts, dirs))
    assert [s["step"] for s in states] == [2,4,4] and states[1]["hdf5"] == states[2]["hdf5"]
    for s in states:
        assert s["ranks"] == 8 and s["hdf5"]["dm"] == 960 and s["hdf5"]["sinks"] == 1
        assert s["hdf5"]["clouds"] == 2109 and s["hdf5"]["stars"] > 0
    full,b = audit(root/"continuous",0,4)
    split,t = audit(root/"resume",2,4)
    np.testing.assert_array_equal(b[b[:,0]>=2][:,[0,1,3,6]], t[:,[0,1,3,6]])
    np.testing.assert_allclose(full["bh_msun"][-2:],split["bh_msun"],rtol=1e-8)
    with h5py.File(dirs[0]/"data_00001.h5") as c, h5py.File(dirs[1]/"data_00002.h5") as a, \
            h5py.File(dirs[2]/"data_00002.h5") as z:
        initial = star_table(c["particles"])
        stars = star_table(a["particles"])
        assert set(initial) == set(b[b[:,0]<2,3]) and set(stars) == set(b[:,3]) == set(star_table(z["particles"]))
        assert set(stars)-set(initial) == set(t[:,3])
        np.testing.assert_allclose([stars[i][1] for i in b[:,3]], b[:,6], rtol=2e-7)
        for key in ("nstep","nstep_coarse","aexp","time"):
            np.testing.assert_allclose(a["header"].attrs[key], z["header"].attrs[key],rtol=1e-12,atol=0)
        errors = {k:max(x["scaled"] for x in levels.values()) for k,levels in grids(a,z).items()}
        for kind,label in [(0,"dm"),(1,"stars"),(2,"clouds")]:
            r,_ = align(a["particles"],z["particles"],kind,stars)
            assert r["count"] == states[1]["hdf5"][label] and r["changed_ids"] == 0
            for k in ("mass","x_1","x_2","x_3","v_1","v_2","v_3"):
                errors[label+"_"+k] = r["fields"][k]["scaled"]
            if kind == 1:
                for k in ("mp0","indtab","tpp"):
                    assert r["fields"][k]["exact"]
                errors["stars_metallicity"] = r["fields"]["metallicity"]["scaled"]
        assert set(a["sinks"]) == set(z["sinks"])
        for k in a["sinks"]:
            errors["sink_"+k] = metric(a["sinks"][k][:],z["sinks"][k][:])["scaled"]
        result = dict(states=states,continuous=full,resume=split,matched_births=len(t),
                      aexp=[s["header"].attrs["aexp"].item() for s in (c,a,z)],errors=errors)
    Path(report).write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    if diagnostic:
        assert [s["match"] for s in states] == [True,True,False]
        assert states[2]["header"] == dict(states[2]["hdf5"], dm=0, clouds=3069)
    else:
        assert all(s["match"] for s in states)
    for k,err in errors.items():
        assert err <= (1e-6 if k in ("phi","f_1","f_2","f_3") else 5e-8), (k,err)


if __name__ == "__main__":
    assert __debug__
    main(Path("."), "result.json")
    if len(sys.argv) == 2:
        main(Path(sys.argv[1]), "rejected_reader.json", diagnostic=True)
