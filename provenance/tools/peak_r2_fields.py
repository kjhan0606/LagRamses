"""Stage GRAFIC inputs without confusing the origin sphere with the refinement mask."""
import json
from pathlib import Path

import numpy as np
from lcdm_g434_metal_layout import stage, uniform_files
from lcdm_g434_trace_density import grid

seed = Path("zoom")
report = json.loads(Path("coverage.json").read_text())
assert report["mode"]=="wide" and report["original_xyz"]==[15,226,88]
assert report["tagged_parents"]==7153 and report["unmarked_children"]==0
test = report["clearance"]
assert test["particles"]==7153*512 and test["min_spare_layers"]>=1
assert test["possible_incoming"]==test["cic_misses"]==test["centre_misses"]==0
levels = range(8,12)
marked = {k:dict(marked_cells=report["levels"][str(k)]["marked"]) for k in levels}
assert marked[11]["marked_cells"]==8*marked[10]["marked_cells"]
octs = (256**3-1)//7+sum(marked[i]["marked_cells"] for i in range(8,11))
assert octs==report["physical_oct_estimate"] and octs<20_000_000
meta = dict(levels=marked,finest_ic=11,physical_oct_estimate=octs)
for b in "ql":
    Path(b).mkdir()
    Path(b,"registration.json").write_text(json.dumps(meta,indent=2)+"\n")
Path("l/matched.json").write_text(json.dumps(dict(marked,box_mpc_h=100.,finest_ic=11),indent=2)+"\n")
rows = [r.replace("  l/","  ") for r in (seed/"products.sha256").read_text().splitlines()
        if "  l/ics/level_" in r]
Path("l/selected_inputs.sha256").write_text("\n".join(rows)+"\n")
stage(Path("l"),seed/"l",primordial=True,levels=levels)
summary = {}
target = (np.array(report["original_xyz"])+report["shift_xyz"])%256
for lev in levels:
    sub = Path(f"ic{lev}")
    q,l = Path("q")/sub,Path("l")/sub
    q.mkdir()
    for key in ("deltab","velbx","velby","velbz","refmap"):
        f = "ic_"+key
        (q/f).symlink_to((seed/"q/ics"/f"level_{lev:03d}"/f).resolve(strict=True))
    (q/"ic_pvar_00014").symlink_to("ic_refmap")
    uniform_files(l,{1:0.})
    uniform_files(q,{1:0.,2:.76,3:.24,13:lev/128.})
    f = 2**(lev-8)
    stats = {}
    for b,d,slot,om in (("q",q,14,.0493017),("l",l,13,.315)):
        chem = {1:0.,2:.76,3:.24}
        if b=="q":
            chem[13] = lev/128.
        uniform_files(d,chem,check=True)
        files = list(d.glob("ic_*"))
        assert len(files)==(10 if b=="q" else 15)
        with (d/"ic_refmap").open("rb") as stream:
            h = stream.read(56)
        for path in files:
            with path.open("rb") as stream:
                assert stream.read(56)==h
        def load(name):
            return grid(d/name,99,lev,box_mpc_h=100.,omega_m=om)
        ref,o = load("ic_refmap")
        mask,_ = load(f"ic_pvar_{slot:05d}")
        rho,_ = load("ic_deltab")
        np.testing.assert_array_equal(mask,ref)
        assert int(mask.sum(dtype=float))==marked[lev]["marked_cells"]
        if b=="q":
            common = mask
            origin = o
            dx = [((np.arange(width)+a)//f-c)**2 for width,a,c in zip(mask.shape[::-1],o,target)]
            region = dx[2][:,None,None]+dx[1][None,:,None]+dx[0][None,None,:] <= 144
            assert region.sum()==7153*f**3 and (mask[region]==1).all()
            # The auxiliary selection is stored outside both RAMSES input trees.
            np.save(f"origin_L{lev}.npy",region,allow_pickle=False)
            np.testing.assert_array_equal(np.load(f"origin_L{lev}.npy",allow_pickle=False),region)
        else:
            np.testing.assert_array_equal(origin,o)
            np.testing.assert_array_equal(mask,common)
        mean = 1+float(np.mean(rho[region],dtype=float))
        mass = float((mask.sum(dtype=float)+(mask*rho).sum(dtype=float))/8**lev)
        if lev==11:
            np.testing.assert_allclose(mean,report["mean_density_over_cosmic"][b],rtol=1e-12)
        stats[b] = dict(mean_density_over_cosmic=mean,origin_gas_fraction=mean*7153/256**3,
                        refinement_gas_fraction=mass,refinement_total_mass_in_gas=mass*.0493017/om)
    summary[lev] = dict(tagged=int(region.sum()),refined=marked[lev]["marked_cells"],
                        start_xyz=origin.tolist(),shape_zyx=list(region.shape),**stats)
print(json.dumps(summary,indent=2,allow_nan=False))
