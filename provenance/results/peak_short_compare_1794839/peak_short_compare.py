"""Separate the wavelength of initial perturbations from the wavelength of later gas growth."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.fft import irfftn, rfftn

sys.path.insert(0, str(Path.cwd()))
from peak_reference_aperture_evolution import average, rows, stencil, grafic_density, snapshot_density
from ramses_snapshot_units import CRITICAL_DENSITY_H1

N = 256
FREQ = np.rint(np.fft.fftfreq(N)*N).astype(int)
R2 = FREQ[:,None,None]**2+FREQ[None,:,None]**2+np.arange(N//2+1)**2
LONG = (R2>0)&(R2<16)
MANY = np.broadcast_to(np.where(np.arange(N//2+1) % (N//2) == 0,1.,2.),R2.shape)
EDGES = (1,4,8,16,32,64,96,112)


def load(root, model):
    x, header = grafic_density(root/"ic8/ic_deltab")
    y, meta = snapshot_density(root/"output_00001/data_00001.h5")
    info = json.loads((root/"summary.json").read_text())
    assert info["saved"] == meta and x.shape == y.shape == (N,)*3
    assert x.min()>-1 and y.min()>-1 and abs(y.mean())<1e-12
    np.testing.assert_allclose([meta[k] for k in ("h0","omega_b","omega_m","boxlen_ini")],
                               [67.36,.0493017,.0493017 if model=="q" else .315,100],rtol=1.e-6)
    np.testing.assert_allclose(meta["aexp"],.02000715729523397,rtol=1.e-10,atol=0)
    np.testing.assert_allclose(header["cell_mpc"]*N*header["h0"]/100,100.,rtol=1e-6)
    mass = CRITICAL_DENSITY_H1*(header["h0"]/100)**2*header["omega_b"]*header["cell_mpc"]**3
    return x,y,mass


def long_part(data):
    modes = rfftn(data)
    np.testing.assert_allclose(np.mean(data**2), np.sum(MANY*abs(modes)**2)/N**6,rtol=1e-12,atol=0)
    modes[~LONG] = 0
    return irfftn(modes)


def scale_comparison(a,b):
    # a is always the reference. Compare growth without fitting an amplitude.
    x,y = (rfftn(t)/N**3 for t in (a,b))
    results = []
    for start,stop in zip(EDGES[:-1],EDGES[1:],strict=True):
        use = (R2>=start**2)&(R2<stop**2)
        def product(m,n):
            return np.dot(MANY[use],(m[use]*n[use].conj()).real)
        xx,yy,xy = product(x,x),product(y,y),product(x,y)
        assert min(xx,yy)>0
        results.append(dict(modes=[start,stop], full_rms=np.sqrt(xx), second_rms=np.sqrt(yy),
                            correlation=xy/np.sqrt(xx*yy), residual_rms=np.sqrt(product(x-y,x-y))))
    return results


def main(paired):
    pilot = rows("pilot.tsv")
    sample = [r for r in rows("catalog.tsv") if r["sample_signs"].startswith("random_")]
    assert len(pilot)==6 and len(sample)==8192
    points = np.array([[int(r["i"+axis]) for axis in "xyz"] for r in pilot+sample])
    with open("apertures.csv") as f:
        ref = {(r["model"],r["site"],int(r["radius_cells"])): r for r in csv.DictReader(f)}
    assert len(ref)==48
    output = []
    stats = {}
    changes = {}
    for key in ("q","l"):
        x,y,mass = load(Path(key),key)
        growth = y-x
        low = long_part(growth)
        fields = [x,y,growth,low,growth-low]
        names = ["initial","final","growth","long_growth","short_growth"]
        stats[key] = dict(full_rms=growth.std(),long_rms=low.std(),short_rms=(growth-low).std())
        changes[key] = growth
        if paired:
            a,b,match = load(Path(key+"_short"),key)
            assert mass==match
            np.testing.assert_allclose(np.linalg.norm(a-x+long_part(x))/np.linalg.norm(a),0.,atol=6.e-8)
            other = b-a
            other_low = long_part(other)
            fields.extend([a,b,other,other_low,other-other_low])
            names.extend(["cut_initial","cut_final","cut_growth","cut_long_growth","cut_short_growth"])
            stats[key]["growth_response"] = scale_comparison(growth,other)
            changes[key+"_short"] = other
        for radius in (2,4,6,8):
            window = stencil(radius)
            values = average(fields,points,window)
            assert np.isfinite(values).all()
            np.testing.assert_allclose(values[:,1]-values[:,0],values[:,2],atol=1e-14)
            np.testing.assert_allclose(values[:,3]+values[:,4],values[:,2],atol=1e-14)
            def diagnostics(u,v):
                return dict(rms_a=np.sqrt(np.mean(u*u)),rms_b=np.sqrt(np.mean(v*v)),
                            same_sign=np.mean(u*v>0),correlation=np.corrcoef(u,v)[0,1])
            rand = values[6:]
            info = {"long_vs_total":diagnostics(rand[:,3],rand[:,2])}
            if paired:
                np.testing.assert_allclose(values[:,8]+values[:,9],values[:,7],atol=1e-14)
                info.update(full_vs_cut=diagnostics(rand[:,2],rand[:,7]),
                            short_full_vs_short_cut=diagnostics(rand[:,4],rand[:,9]))
            stats[key][str(radius)] = info
            for site,v in zip(pilot,values[:6],strict=True):
                label = site["sample_signs"]
                r = ref[key,label,radius]
                row = dict(site=label,model=key,radius_cells=radius)
                row.update(zip(names,v,strict=True))
                row["mass_gain_msun"] = v[2]*mass*len(window)
                np.testing.assert_allclose([v[0],v[1],row["mass_gain_msun"]],
                    [float(r[k]) for k in ("initial_delta","final_delta","mass_change_msun")],rtol=1e-9,atol=1e-12)
                if paired:
                    row["cut_mass_gain_msun"] = v[7]*mass*len(window)
                output.append(row)
    stats["q_vs_l_growth"] = scale_comparison(changes["q"],changes["l"])
    if paired:
        stats["q_vs_l_cut_growth"] = scale_comparison(changes["q_short"],changes["l_short"])
    with open("sites.csv","x") as f:
        writer = csv.DictWriter(f,fieldnames=list(output[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(output)
    Path("stats.json").write_text(json.dumps(stats,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    assert sys.argv[1] in ("reference","paired")
    main(sys.argv[1]=="paired")
