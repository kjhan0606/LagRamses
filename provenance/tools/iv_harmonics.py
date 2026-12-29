"""In-plane forces when the applied field rotates relative to two equal neighbours."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from peak_ddo154_rings import r, sample_planes

A0 = 1.2e-10
ANGLES = dict(u0=0, u45=45, u90=90, t0=0, t45=45, t90=90, t225=225)


def planes(path, angles, box, dx, scale, tests):
    rows = (path/"checks.txt").read_text().splitlines()
    assert [line.split()[0] for line in rows] == list(ANGLES)
    out = {}
    for line in rows:
        tag, *fields = line.split()
        values = np.array(fields, float)
        assert len(values) == 10 and np.isfinite(values).all()
        assert max(values[:2]) <= 1.e-9 and abs(values[2]) <= 1.e-12
        np.testing.assert_allclose(values[3:6], 0., atol=1.e-8)
        a = np.deg2rad(ANGLES[tag])
        ext = np.array([np.cos(a), np.sin(a), 0.])*tests[1, 3]
        np.testing.assert_allclose(values[6:9], ext, atol=1.e-15, rtol=0)
        np.testing.assert_allclose(values[9], tests[0 if tag[0]=="u" else 5, -1], rtol=1.e-10, atol=0)
        data = np.fromfile(path/(tag+".bin"), dtype="<f8").reshape(-1, 9)
        assert np.isfinite(data).all()
        x, y, z = [np.unique(v) for v in data[:, :3].T]
        np.testing.assert_array_equal(z, [-dx/2, dx/2])
        assert len(data) == len(x)*len(y)*2 == len(np.unique(data[:, :3], axis=0))
        for axis in (x, y):
            np.testing.assert_array_equal(np.diff(axis), dx)
            assert axis[2]*box < -r[-1] and axis[-3]*box > r[-1]
        order = np.lexsort((data[:, 2],data[:, 1],data[:, 0]))
        grid = data[order, 3:7].reshape(len(x), len(y), 2, 2, 2).mean(2)
        out[tag] = scale*RegularGridInterpolator((x*box, y*box), grid)(r[:, None, None]*angles)
    return out


def modes(g, theta):
    # Complex Cartesian potential gradient in the rotating polar basis.
    f = (g[..., 0]+1j*g[..., 1])*np.exp(-1j*theta)
    # Combining the radial and tangential dipoles removes any constant vector
    # without choosing a central cell. The sign convention is inward positive.
    m1 = np.mean(f.conj()*np.exp(1j*theta), axis=1)
    m2 = 2*np.mean(f.real*np.exp(2j*theta), axis=1)
    m3 = 2*np.mean(f.real*np.exp(3j*theta), axis=1)
    return dict(mean=f.real.mean(1), dipole=m1, quad=m2, third=m3)


def verify(theta):
    phase = .67
    for a in (0., phase, np.pi):
        z = np.exp(1j*(2*theta-a))
        z += (np.cos(2*(theta-a))+.5*np.cos(3*(theta-a)))*np.exp(1j*theta)
        z += 7.3-5.4j
        output = modes(np.stack((z.real,z.imag), axis=1)[None],theta)
        np.testing.assert_allclose(output["mean"],0.,atol=1.e-14)
        for key, n, v in [("dipole",1,1.),("quad",2,1.),("third",3,.5)]:
            np.testing.assert_allclose(output[key], v*np.exp(1j*n*a), atol=1.e-14, rtol=0)


def analyse(path, rows):
    old = path/"parent"
    ref,theta,direction,length,time,_,tests,dx,box,edge,_ = sample_planes(old)
    verify(theta)
    scale = length/time**2/100/A0
    fields = {k:v*scale for k,v in ref.items()}
    fields.update(planes(path, direction, box, dx, scale, tests))
    idx = dict(box_kpc=box, dx_pc=dx*box*1000, edge_kpc=edge, job=path.name)
    modes_by_model = {}
    for i,model in enumerate(("Newton","QUMOND")):
        g = {k:v[:, :, i] for k,v in fields.items()}
        np.testing.assert_allclose(g["u0"], g["uniform"], rtol=1.e-7, atol=2.e-9)
        if i == 0:
            for key in ANGLES:
                np.testing.assert_allclose(g[key], g["disc" if key[0]=="u" else "disc_pair"],
                                           rtol=1.e-7, atol=2.e-9)
        full = {key:modes(v,theta) for key,v in g.items()}
        modes_by_model[model] = full
        for key in ANGLES:
            half = modes(g[key][:,::2],theta[::2])
            for k,val in half.items():
                np.testing.assert_allclose(full[key][k],val,atol=2.e-5,rtol=0)
        for key in ("mean","dipole","quad","third"):
            sign = -1 if key in ("dipole","third") else 1
            np.testing.assert_allclose(full["t45"][key],sign*full["t225"][key],atol=2.e-7,rtol=0)
        for key,vals in full.items():
            for j,radius in enumerate(r):
                row = dict(**idx, model=model, source=key, radius_kpc=radius, mean_a0=vals["mean"][j])
                for k in ("dipole","quad","third"):
                    row[k+"_cos_a0"] = vals[k][j].real
                    row[k+"_sin_a0"] = vals[k][j].imag
                rows.append(row)

    full = modes_by_model["QUMOND"]
    base = full["disc"]["mean"]
    assert np.all(base > 0)
    report = dict(**idx, applied_a0=tests[1,3])
    # Coefficients are relative to the isolated radial force at each radius.
    for k,n in (("dipole",1),("quad",2),("third",3)):
        get = lambda name: full[name][k]/base
        q = get("disc_pair")-get("disc")
        u = np.array([get("u"+a)-get("disc") for a in ("0","45","90")])
        t = np.array([get("t"+a)-get("disc_pair") for a in ("0","45","90")])
        phase = np.exp(1j*n*np.deg2rad([0.,45.,90.]))[:,None]
        norm = lambda arr: float(np.sqrt(np.mean(abs(arr)**2)))
        single = get("disc_one")-get("t0")
        measure = lambda a: dict(rms=norm(a), last_real=a[-1].real, last_imag=a[-1].imag)
        report[k] = dict(tide=measure(q), uniform=measure(u[0]), parallel=measure(t[0]),
                         diagonal=measure(t[1]), perpendicular=measure(t[2]),
                         single_minus_pair_with_field=measure(single),
                         interaction_rms=norm(t-u), rotating_template_rms=norm(u-u[0]*phase),
                         newtonian_change=norm((modes_by_model["Newton"]["t90"][k]-
                                                modes_by_model["Newton"]["t0"][k])/base))
    return report


if __name__ == "__main__":
    records = []
    results = [analyse(Path(p),records) for p in sys.argv[1:]]
    assert results
    with open("harmonics.csv","x",newline="") as f:
        table = csv.DictWriter(f,fieldnames=records[0],lineterminator="\n")
        table.writeheader()
        table.writerows(records)
    Path("summary.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
