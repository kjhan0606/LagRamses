"""Prepare two nested GRAFIC trees and integrate the disjoint gas volumes."""
import json
from pathlib import Path
import sys
import numpy as np
from lcdm_g434_metal_layout import stage, uniform_files
from lcdm_g434_trace_density import grid

mode = sys.argv[1]
assert mode in ("pilot","trial","ellipsoid")
pilot = mode in ("pilot","ellipsoid")
traced = mode=="ellipsoid"
lo,hi,branch = (8,14,"l") if pilot else (6,9,"tier")
source = Path("zoom")
levels = range(lo,hi+1)
report = json.loads((source/"summary.json").read_text())
if pilot:
    check = json.loads(Path("coverage.json").read_text())
    assert check["mode"]==mode
    centre = (np.array([15,226,88])+check["shift"])%256
    for name in (("wide","central","source") if traced else ("wide","central")):
        s = check[name]["clearance"]
        assert not (check[name]["holes"] or s["cic_misses"] or s["possible_incoming"] or s["centre_misses"])
        assert s["min_spare_layers"]>=1
if traced:
    parents = (np.loadtxt("source.csv",skiprows=1,delimiter=",",dtype=int)+check["shift"])%256
    assert len(np.unique(parents,axis=0))==len(parents)==50
marked = {i:dict(marked_cells=report["q"][str(i)]["count"]) for i in levels}
octs = (8**lo-1)//7+sum(marked[i]["marked_cells"] for i in range(lo,hi))
reg = dict(levels=marked,finest_ic=hi,physical_oct_estimate=octs)
for key in "ql":
    Path(key).mkdir()
    Path(key,"registration.json").write_text(json.dumps(reg,indent=2)+"\n")
Path("l/matched.json").write_text(json.dumps(dict(marked,box_mpc_h=100.,finest_ic=hi),indent=2)+"\n")
rows = [r.replace(f"  {branch}/","  ") for r in (source/"products.sha256").read_text().splitlines()
        if f"  {branch}/ics/level_" in r]
Path("l/selected_inputs.sha256").write_text("\n".join(rows)+"\n")
stage(Path("l"),source/branch,primordial=True,levels=levels)
summary = {}
for i in levels:
    q,l = [Path(b,f"ic{i}") for b in "ql"]
    q.mkdir()
    for key in ("deltab","velbx","velby","velbz","refmap"):
        name = "ic_"+key
        (q/name).symlink_to((source/"q/ics"/f"level_{i:03d}"/name).resolve(strict=True))
    (q/"ic_pvar_00014").symlink_to("ic_refmap")
    uniform_files(q,{1:0.,2:.76,3:.24,13:i/128.})
    uniform_files(l,{1:0.})
    data = {}
    for b,d,slot,om in (("q",q,14,.0493017),("l",l,13,.315)):
        chem = {1:0.,2:.76,3:.24}
        if b=="q":
            chem[13] = i/128.
        uniform_files(d,chem,check=True)
        files = list(d.glob("ic_*"))
        assert len(files)==(10 if b=="q" else 15)
        with (d/"ic_refmap").open("rb") as stream:
            header = stream.read(56)
        for path in files:
            with path.open("rb") as stream:
                assert stream.read(56)==header
        def load(name):
            return grid(d/name,99,i,box_mpc_h=100.,omega_m=om)
        flag,o = load("ic_refmap")
        tracer,_ = load(f"ic_pvar_{slot:05d}")
        np.testing.assert_array_equal(tracer,flag)
        rho,_ = load("ic_deltab")
        assert np.isfinite(rho).all() and rho.min()>-1
        if b=="q":
            common,off = flag,o
            assert np.count_nonzero(flag)==marked[i]["marked_cells"]
            if i==lo:
                active = np.ones_like(flag,dtype=bool)
            else:
                start = off-2*previous_off
                stop = start+flag.shape[::-1]
                assert (start>=0).all() and (stop<=2*np.array(previous.shape[::-1])).all()
                assert (start%2==0).all() and (stop%2==0).all()
                sub = previous[tuple(slice(a//2,z//2) for a,z in zip(start[::-1],stop[::-1]))]
                active = sub.astype(bool).repeat(2,0).repeat(2,1).repeat(2,2)
                assert int(active.sum())==8*marked[i-1]["marked_cells"]
            assert (flag<=active).all()
            leaf = active if i==hi else active & (flag==0)
            masks = {"box":leaf}
            if pilot:
                dist = [((np.arange(n)+a)//2**(i-lo)-c)**2 for n,a,c in zip(flag.shape[::-1],off,centre)]
                r2 = dist[0][None,None,:]+dist[1][None,:,None]+dist[2][:,None,None]
                masks.update(central=leaf & (r2<=1),wide=leaf & (r2<=144))
                if traced:
                    selected = np.zeros_like(leaf)
                    for c in parents:
                        lo_idx = c*2**(i-lo)-off
                        hi_idx = lo_idx+2**(i-lo)
                        assert np.all(lo_idx>=0) and np.all(hi_idx<=flag.shape[::-1])
                        selected[tuple(slice(a,z) for a,z in zip(lo_idx[::-1],hi_idx[::-1]))] = True
                    masks["source"] = leaf & selected
                    if i<hi:
                        assert not masks["source"].any()
            previous,previous_off = flag,off
        else:
            np.testing.assert_array_equal(common,flag)
            np.testing.assert_array_equal(off,o)
        for name,m in masks.items():
            row = data.setdefault(name,dict(cells=int(m.sum())))
            # Units of one mean-density L8 gas cell in the real pilot.
            row[b] = (row["cells"]+float(rho[m].sum(dtype=float)))/8**(i-lo)
    summary[i] = data

regions = {}
volumes = dict(box=8**lo)
if pilot:
    volumes.update(central=7,wide=7153)
if traced:
    volumes["source"] = 50
for name,expected in volumes.items():
    count = sum(summary[i][name]["cells"] for i in levels)
    volume = sum(summary[i][name]["cells"]/8**(i-lo) for i in levels)
    assert volume==expected
    row = regions[name] = dict(cells=count,volume=volume)
    for b in "ql":
        row[b] = sum(summary[i][name][b] for i in levels)/volume
        if name=="box":
            np.testing.assert_allclose(row[b],1.,rtol=2.e-6,atol=0)
assert regions["box"]["cells"]==1+7*octs
if pilot:
    assert regions["central"]["cells"]==7*64**3
    assert all(summary[i]["wide"]["cells"]==0 for i in range(8,11))
if traced:
    assert regions["source"]["cells"]==check["source"]["clearance"]["particles"]==50*64**3
    assert check["budget"]["cdm"]==1+7*check["budget"]["octs"]
print(json.dumps(dict(mode=mode,levels=summary,regions=regions),indent=2,allow_nan=False))
