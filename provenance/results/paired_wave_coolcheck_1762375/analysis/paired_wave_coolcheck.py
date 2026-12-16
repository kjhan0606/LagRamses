"""Compare cooling and temporal discretization in the matched gas pairs."""
import csv
import json
from pathlib import Path
import numpy as np

BANDS = ((0,7),(7,15),(10,15))


def coarsen(data):
    assert data.shape == (64,)*3
    data = (data.astype(np.longdouble)-1.).reshape(32,2,32,2,32,2).mean(axis=(1,3,5))
    return np.array((data-data.mean())/(1.+data.mean()),dtype="<f8")


def read_cooling():
    fields, states, clocks = {}, {}, {}
    initial = None
    for dt in (".02",".01"):
        for gas in ("newtonian","qumond"):
            key = "cool"+dt+"_"+gas
            with np.load(key+".npz") as f:
                clk = f["clock"]
                assert np.all(np.diff(clk,axis=0)>0)
                clocks[key] = clk
                seed = coarsen(f["initial"])
                if initial is None:
                    initial = seed
                np.testing.assert_array_equal(seed,initial)
                fields[key] = coarsen(f["final"])
            states[key] = json.loads(Path(key+".json").read_text())
    np.testing.assert_array_equal(clocks["cool.02_newtonian"],clocks["cool.02_qumond"])
    np.testing.assert_array_equal(clocks["cool.01_newtonian"],clocks["cool.01_qumond"])
    coarse, fine = clocks["cool.02_newtonian"],clocks["cool.01_newtonian"]
    assert len(coarse) == 69 and len(fine) == 137
    np.testing.assert_allclose(coarse[:,1:],fine[::2,1:],atol=1.e-11,rtol=0.)
    return fields,states,coarse


def compare(fields, clock):
    with np.load("reference.npz") as ref:
        np.testing.assert_array_equal(clock,ref["clock"])
        bases = {g: ref["mc_"+g] for g in ("newtonian","qumond")}
    fields.update({"adiabatic_"+g: v for g,v in bases.items()})
    wave = np.fft.fftfreq(32)*32
    k2 = sum(v*v for v in np.ix_(wave,wave,wave))
    d = {}
    for mode in ("adiabatic","cool.02","cool.01"):
        for b in ("qumond","newtonian"):
            d[mode,b] = np.fft.fftn(fields[mode+"_"+b],norm="forward")
        d[mode,"difference"] = d[mode,"qumond"]-d[mode,"newtonian"]
        np.testing.assert_allclose(d[mode,"difference"],np.fft.fftn(
            fields[mode+"_qumond"]-fields[mode+"_newtonian"],norm="forward"),rtol=0.,atol=4.e-19)
    rows = []
    for lo,hi in BANDS:
        m = (k2>lo**2)&(k2<=hi**2)
        ref = np.linalg.norm(d["adiabatic","difference"][m])
        assert ref>0.
        for field in ("newtonian","qumond","difference"):
            a,b,c = [d[tag,field][m] for tag in ("adiabatic","cool.02","cool.01")]
            for check,l,r in (("cooling",b,a),("halving_dt",c,b)):
                rows.append(dict(band=f"{lo}_{hi}",field=field,comparison=check,
                                 modes=int(m.sum()),adiabatic_difference_norm=ref,
                                 absolute=np.linalg.norm(l-r),relative_to_adiabatic_gap=np.linalg.norm(l-r)/ref,
                                 reference_norm=np.linalg.norm(r),ratio_of_norms=np.linalg.norm(l)/np.linalg.norm(r)))
    return rows


def write(file, rows):
    with Path(file+".csv").open("x") as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    fields,states,clock = read_cooling()
    rows = compare(fields,clock)
    for r in rows:
        if r["field"]=="difference":
            print(r["band"],r["comparison"],"fraction of adiabatic contrast",r["relative_to_adiabatic_gap"])
    print("Matched final redshift",1/clock[-1,1]-1)
    write("response",rows)
    for key,s in states.items():
        print(key,"minimum T/mu",s["min_T_over_mu"],"U/U0",s["endpoints"]["U_over_U0"],
              "thermal exchange in code units / U0",s["cooling"]["sum_code_over_initial_U"])
    with Path("fields.npz").open("xb") as f:
        np.savez_compressed(f,clock=clock,**fields)
