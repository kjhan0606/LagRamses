"""Compare arrival and capture fractions at fixed parent coordinates."""
import json
from pathlib import Path
import sys
import numpy as np
from peak_idtrace import CENTRE, d2, grid

load = lambda p: json.loads(Path(p).read_text())
radii = ("0","2","4","12")


def metrics(total, inside, original_mass):
    assert total>0 and original_mass>0 and np.isfinite([total,inside,original_mass]).all()
    return dict(origin_fraction=inside/total, captured_fraction=inside/original_mass,
                aperture_over_origin=total/original_mass)


def gas_initial(b, overlap):
    om = .315 if b=="l" else .0493017
    rho, zero = grid(Path(b,"ic8/ic_deltab"),99,8,box_mpc_h=100.,omega_m=om)
    mask, start = grid(Path(b,"ic8/ic_pvar_00013"),99,8,box_mpc_h=100.,omega_m=om)
    assert not zero.any() and not start.any()
    assert mask.shape==rho.shape==(256,)*3 and np.isin(mask,[0,1]).all()
    cells = np.argwhere(mask.T)
    dist2 = d2(cells)
    assert len(cells)==7153 and dist2.max()==144
    mass = 1+rho.T[tuple(cells.T)].astype(float)
    rows = {}
    for r,expect in zip(radii,[1,33,257,7153]):
        selected = dist2<=int(r)**2
        assert selected.sum()==expect
        m = mass[selected].sum()
        rows[r] = metrics(m,m,mass.sum())
        np.testing.assert_allclose(rows[r]["captured_fraction"],overlap[b]["capture"][r],rtol=1.e-12)
    return rows


def gas_final(record, overlap):
    target, = (s for s in record["sites"] if s["rank"]==2)
    assert target["xyz"]==CENTRE.tolist()
    rows = {}
    for row in target["radii"]:
        r = str(row["radius_cells"])
        m = row["gas_mass"]
        stat = metrics(m, m*row["origin_fraction"], record["final_mass"])
        stat["outside_bounds_mass"] = row["outside_bounds_mass"]
        np.testing.assert_allclose(stat["captured_fraction"],
                                   [row["captured_fraction"],overlap["capture"][r]],rtol=1.e-8,atol=1.e-12)
        rows[r] = stat
    assert set(rows)==set(radii)
    return rows


def dark(rows):
    result = {}
    for r in radii:
        a = rows[r]
        assert a["complete"]+a["partial"]+a["outside"]==a["particles"]
        if a["particles"]:
            stat = metrics(a["particles"],a["from_tag"],7153)
            np.testing.assert_allclose([stat["origin_fraction"],stat["captured_fraction"]],
                                       [a["purity"],a["capture"]],rtol=1.e-12)
        else:
            stat = dict(origin_fraction=None,captured_fraction=0.,aperture_over_origin=0.)
        result[r] = dict(**stat,particles=a["particles"],partial=a["partial"],outside=a["outside"])
    return result


def verify_table(table, counts):
    assert table.shape[1]==10
    assert len(np.unique(table[:,0]))==len(table)
    assert ((table[:,1:7]>=0)&(table[:,1:7]<256)).all()
    np.testing.assert_array_equal(d2(table[:,1:4]),table[:,8])
    np.testing.assert_array_equal(d2(table[:,4:7]),table[:,7])
    assert ((table[:,9]>=0)&(table[:,9]<=512)).all()
    for r in radii:
        cut = table[table[:,7]<=int(r)**2]
        row = counts[r]
        assert [len(cut),int((cut[:,8]<=144).sum()),int((cut[:,9]==512).sum()),int((cut[:,9]==0).sum())]==[
            row[k] for k in ("particles","from_tag","complete","outside")]


def run(mode):
    assert metrics(3.,2.,8.)==dict(origin_fraction=2/3,captured_fraction=.25,aperture_over_origin=.375)
    ref = load("initial.json")
    overlap = load("overlap.json")
    initial = dict(cdm=dark(ref["initial_apertures"]))
    for b in "ql":
        initial[b] = gas_initial(b,overlap["initial"])
    result = dict(initial=initial)
    if mode=="final":
        old = load("reference.json")
        assert old==result
        trace = load("trace/summary.json")
        assert trace["mode"]=="parent" and trace["mapping"]==ref["mapping"]
        table = np.loadtxt("trace/origins.csv",delimiter=",",skiprows=1,ndmin=2,dtype=np.int64)
        verify_table(table,trace["aperture"])
        final = result["final"] = dict(cdm=dark(trace["aperture"]))
        for b in "ql":
            gas = load(b+"/summary.json")
            np.testing.assert_allclose(gas["a"],trace["endpoint"]["a"],rtol=1.e-10,atol=0)
            final[b] = gas_final(gas,overlap["final"][b])
    else:
        assert mode=="initial"
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    run(sys.argv[1])
