"""Separate changing the gravity law from deleting the initial long wavelengths."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path.cwd()))
import peak_parent_spectra as ps
from g434_matched_density import snapshot_density
from peak_reference_aperture_evolution import average, rows, stencil


def table(name, data):
    assert all(np.isfinite(v) for row in data for v in row.values() if not isinstance(v,str))
    with open(name+".csv","x") as f:
        writer = csv.DictWriter(f,fieldnames=list(data[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def first_force(root):
    text = (root/"rank_0.log").read_text()
    v = np.asarray(text.split("RAR_QUMOND_PUBLICATION_V1",1)[1].split()[:10],float)
    assert len(v)==10 and v[0]==0 and v[2]==256**3 and v[3]==1 and v[9]>0
    assert np.isfinite(v).all() and max(abs(v[5:7])) < 1e-9
    if root.name.startswith("n"):
        assert v[4]==0 and v[7]==0
    else:
        assert v[4]==1
    return v[9]


def summary(q,n,l,w):
    def rms(v):
        return np.sqrt(np.dot(w,abs(v)**2))
    g = l-n
    d = q-n
    scale = rms(g)
    aligned = np.dot(w,(g.conj()*d).real)/scale**2
    transverse = rms(d-aligned*g)/scale
    gain = 1-(rms(l-q)/scale)**2
    np.testing.assert_allclose(gain,2*aligned-aligned**2-transverse**2,atol=1.e-12)
    return dict(q=rms(q),n=rms(n),l=rms(l),q_n=rms(d),l_n=scale,l_q=rms(l-q),
                projection=aligned,off_axis=transverse,gain=gain)


def interaction(a,b,w):
    # a and b store Q, baryon Newtonian and LCDM for the full and cut initial fields.
    def rms(x):
        return np.sqrt(np.dot(w,abs(x)**2))
    full = a[0]-a[1]
    cut = b[0]-b[1]
    response = full-cut
    np.testing.assert_allclose(response,(a[0]-b[0])-(a[1]-b[1]),rtol=1e-10,atol=1e-15)
    cross = np.dot(w,(full*cut.conj()).real)
    return dict(full=rms(full),cut=rms(cut),difference=rms(response),
                difference_over_full=rms(response)/rms(full),
                correlation=cross/(rms(full)*rms(cut)),
                q_change=rms(a[0]-b[0]),n_change=rms(a[1]-b[1]),l_change=rms(a[2]-b[2]))


def main(paired):
    pilot = rows("pilot.tsv")
    random = [row for row in rows("catalog.tsv") if row["sample_signs"].startswith("random_")]
    assert len(pilot)==6 and len(random)==8192
    points = np.array([[int(r["i"+a]) for a in "xyz"] for r in pilot+random])
    old = list(csv.DictReader(open("old_sites.csv")))
    bands = list(csv.DictReader(open("old_bands.csv")))
    assert len(old)==6 and len(bands)==10
    stats, sites, joint, start = [], [], [], []
    store = {}
    for key in ("full","cut"):
        p = [Path(key,b) for b in ("q","n","l")]
        q0, n0 = (first_force(Path("start",key,b)) for b in ("q","n"))
        start.append(dict(seed=key,q=q0,n=n0,ratio=q0/n0))
        if key=="cut" and not paired:
            break
        profiles, summaries = [], []
        for folder in p:
            meta = json.loads((folder/"summary.json").read_text())
            np.testing.assert_allclose(meta["aexp"],.02000715729523397,atol=0,rtol=1e-10)
            np.testing.assert_allclose(meta["saved"]["omega_m"],.315 if folder.name=="l" else .0493017,rtol=1e-6)
            summaries.append(meta)
            fields,_ = ps.final(folder,meta)
            data, info = snapshot_density(folder/"output_00001/data_00001.h5")
            assert info == meta["saved"] and data.min()>-1
            inner = average([data],points,stencil(2)).ravel()
            outside = stencil(4)
            shell = average([data],points,outside[np.sum(outside**2,axis=1)>4]).ravel()
            profiles.append((fields[0],fields[1],inner-shell))
            del data,fields
        q,n,l = summaries
        assert q["initial"] == n["initial"] and q["sites_xyz"] == n["sites_xyz"]
        for name in ("steps","time_start","time_final","gas_mass_code","aexp","min_dt","leaves"):
            np.testing.assert_allclose(q[name],n[name],rtol=1e-10,atol=0)
        assert q["stars"]==n["stars"]==q["sinks"]==n["sinks"]==0
        store[key] = list(zip(*profiles, strict=True))
        for j,site in enumerate(pilot):
            label = site["sample_signs"]
            qv,nv,lv = (v[j] for v in store[key][2])
            if key=="full":
                ref, = [r for r in old if r["site"]==label]
                np.testing.assert_allclose([qv,nv,lv],[float(ref[t]) for t in "qnl"],rtol=1e-8,atol=1e-14)
            sites.append(dict(seed=key,site=label,q=qv,n=nv,l=lv,q_minus_n=qv-nv,l_minus_q=lv-qv))
        for j,label in enumerate(("delta","compression","core_minus_shell")):
            limits = [(1,4),(4,8),(8,16),(16,32),(1,32),(4,32),(32,64),(64,112)] if j<2 else [(0,0)]
            for left,right in limits:
                mask = (ps.modes>=left**2)&(ps.modes<right**2) if j<2 else slice(6,None)
                w = ps.weights[mask] if j<2 else np.full(len(random),1/len(random))
                v = [x[mask] for x in store[key][j]]
                row = dict(field=label,n_min=left,n_stop=right)
                metric = summary(*v,w)
                if key=="full":
                    if j<2 and (left,right) in limits[:5]:
                        ref, = [r for r in bands if r["field"]==label and
                                int(r["n_min"])==left and int(r["n_stop"])==right]
                        for name,value in metric.items():
                            np.testing.assert_allclose(value,float(ref[name]),rtol=1e-9,atol=1e-14)
                    same = interaction(v,v,w)
                    assert same["difference"]==0 and abs(same["correlation"]-1)<1e-12
                else:
                    original = [x[mask] for x in store["full"][j]]
                    joint.append(dict(**row,**interaction(original,v,w)))
                stats.append(dict(seed=key,**row,**metric))
    table("initial_force",start)
    table("gravity",stats)
    table("sites",sites)
    if paired:
        table("interaction",joint)


if __name__=="__main__":
    assert sys.argv[1] in ("reference","paired")
    main(sys.argv[1]=="paired")
