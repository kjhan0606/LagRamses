"""Compare fixed Eulerian gas changes with z=99 force and mass flux."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn, irfftn
from scipy.io import FortranFile
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.stats import spearmanr
from g434_matched_density import grafic_density


def read(path):
    return json.loads(Path(path).read_text())


def confirm_sites(delta, sites):
    # Reconstruct the selection independently from the binary32 GRAFIC field.
    f = np.rint(256*np.fft.fftfreq(256)).astype(int)
    s = f[:,None,None]**2 + f[None,:,None]**2 + np.arange(129)**2
    d = irfftn(rfftn(delta)*((16 <= s) & (s <= 112**2))*np.exp(-.5*(2*np.pi/256)**2*s))
    found = np.argwhere((d >= 2*d.std()) & (d == maximum_filter(d,3,mode="wrap")))
    np.testing.assert_array_equal(found, sites)


def compare(x, y):
    x,y = np.asarray(x),np.asarray(y)
    assert x.shape == y.shape == (54,) and np.isfinite([x,y]).all()
    return dict(rho=float(spearmanr(x,y).statistic), opposite=int((x*y<0).sum()),
                both_positive=int(((x>0)&(y>0)).sum()), both_negative=int(((x<0)&(y<0)).sum()))


def flux(folder, delta, dx):
    # -div[(1+delta) v_pec] in km/s per comoving Mpc, centred differences.
    # The continuity equation contributes an additional positive factor 1/a.
    result = np.zeros_like(delta)
    with FortranFile(folder/"ic_deltab","r") as stream:
        header = stream.read_record(np.uint8)
    for axis, name in enumerate("xyz"):
        with FortranFile(folder/("ic_velb"+name),"r") as stream:
            np.testing.assert_array_equal(stream.read_record(np.uint8),header)
            v = np.empty_like(delta)
            for plane in v:
                plane[:] = stream.read_reals("<f4").reshape(256,256)
        j = (1+delta)*v.T
        result += (np.roll(j,1,axis)-np.roll(j,-1,axis))/(2*dx)
    assert np.isfinite(result).all() and abs(result.mean()) < 1e-12*result.std()
    return result


def run(mode):
    case = read("selection.json")["cases"][0]
    assert case["seed"] == 0 and len(case["sites"]) == 54
    ix = tuple(np.asarray(case["sites"]).T)
    result = dict(sites_xyz=case["sites"],mode=mode)
    if mode == "pair":
        start = read("baseline.json")
        assert start["sites_xyz"] == case["sites"] and start["mode"] == "initial"
    for key, force_name in (("q","q_total"),("l","lcdm")):
        force = np.asarray(case["fields"][force_name])
        row = result[key] = dict(force=force.tolist())
        if mode == "initial":
            folder = Path("music")/key/"ics/level_008"
            d, meta = grafic_density(folder/"ic_deltab")
            np.testing.assert_allclose(meta["cell_mpc"]*256*.6736,100.,rtol=2e-6)
            if key == "q":
                confirm_sites(d,case["sites"])
            rate = flux(folder,d,meta["cell_mpc"])
            row["header"] = meta
        else:
            data = read(key+".json")
            assert data["sites_xyz"] == case["sites"]
            saved = data["saved"]
            assert .020 <= saved["aexp"] < .021
            np.testing.assert_allclose(data["aexp"],saved["aexp"],rtol=1e-10,atol=0)
            row["saved"] = saved
        for name in ("contrast","smoothed"):
            if mode == "initial":
                def sample(a):
                    return (a if name=="contrast" else gaussian_filter(a,1.,mode="wrap"))[ix]
                flow = sample(rate)
                row[name] = dict(initial=sample(d).tolist(),flux=flow.tolist(),
                                 force_vs_flux=compare(force,flow))
            else:
                record = start[key][name]
                initial = np.asarray(data["initial"][name])
                np.testing.assert_allclose(initial,record["initial"],rtol=1e-12,atol=1e-16)
                change = np.asarray(data["final"][name])-initial
                row[name] = dict(change=change.tolist(),positive=int((change>0).sum()),
                                 median=float(np.median(change)),force_vs_change=compare(force,change),
                                 flux_vs_change=compare(record["flux"],change))
    if mode=="pair":
        for attr in ("aexp","h0","boxlen_ini"):
            np.testing.assert_allclose(result["q"]["saved"][attr],result["l"]["saved"][attr],
                                       atol=0,rtol=1e-10)
    var = "change" if mode=="pair" else "flux"
    result["cross"] = {name:compare(result["q"][name][var],result["l"][name][var])
                       for name in ("contrast","smoothed")}
    return result


if __name__=="__main__":
    assert sys.argv[1] in ("initial","pair")
    print(json.dumps(run(sys.argv[1]),indent=2,allow_nan=False))
