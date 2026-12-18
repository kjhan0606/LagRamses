"""Test whether changing the gas seed velocity changes the paired gravity response."""
import json
from pathlib import Path
import sys
import h5py
import numpy as np
from peak_zoom_curl import load_leaves
from ramses_snapshot_units import physical_units, M_PER_KPC


def read(key, centre):
    path = Path(key, "output_00001/data_00001.h5")
    model = "l" if key=="l" else "q"
    v,mask,origin,a = load_leaves(model,path,"velocity")
    start = centre-origin-64
    assert (start>=0).all() and (start+128<=mask.shape).all()
    region = tuple(slice(i,i+128) for i in start)
    assert mask[region].all()
    with h5py.File(path) as h:
        attrs = h["header"].attrs
        if model=="q":
            assert attrs["nstep_coarse"].item()==attrs["qumond_source_generation"].item()==8
        u = physical_units(path,a,*(attrs[k].item() for k in ("boxlen_ini","h0","omega_m")))
    return v[(slice(None),)+region].copy()*(u.box_kpc*M_PER_KPC/u.time_seconds), (a,u.box_kpc/16384)


def summarize(q,n,l,qs,ns,s):
    # Form the interaction before squaring to preserve signs and all cross terms.
    g = q-n
    h = qs-ns
    interaction = h-g
    np.testing.assert_allclose(interaction,(qs-q)-(ns-n),rtol=1e-9,atol=1e-10)
    fields = (g,h,interaction,q-l)
    rows = {}
    for order in (1,2):
        gram = np.zeros((4,4))
        centered = np.zeros_like(gram)
        count = 0
        for axis in range(3):
            def increment(v):
                a = np.moveaxis(v,axis+1,1)
                x = a[:,s:]-a[:,:-s]
                return x if order==1 else x[:,s:]-x[:,:-s]
            block = np.stack([increment(v) for v in fields]).reshape(4,3,-1)
            count += block.shape[-1]
            flat = block.reshape(4,-1)
            gram += flat@flat.T
            block -= block.mean(axis=2,keepdims=True)
            centered += flat@flat.T
        size = q.shape[1]
        assert count==3*(size-order*s)*size**2
        def describe(m):
            rms = np.sqrt(np.diag(m)/count)
            assert min(rms[0],rms[1],rms[3])>0 and np.isfinite(rms).all()
            np.testing.assert_allclose(m[2,2],m[0,0]+m[1,1]-2*m[0,1],
                                       rtol=1e-10,atol=1e-12*(m[0,0]+m[1,1]))
            return dict(samples=count,original=rms[0],swapped=rms[1],interaction=rms[2],
                        full_contrast=rms[3],response_cosine=m[0,1]/(count*rms[0]*rms[1]),
                        interaction_over_original=rms[2]/rms[0],
                        interaction_over_full=rms[2]/rms[3],original_over_full=rms[0]/rms[3],
                        signed_projection_on_original=m[2,0]/m[0,0])
        if order==1:
            rows["increment"] = describe(gram)
            rows["varying_increment"] = describe(centered)
        else:
            rows["second_difference"] = describe(gram)
    return rows


def test():
    x = np.indices((12,)*3,dtype=float)
    v = x**2
    for k in (1,3):
        for gain in (1,-2,2):
            for row in summarize(2*v,v,-v,5*x+gain*v+8,5*x+8,k).values():
                np.testing.assert_allclose([row["interaction_over_original"],
                                            row["signed_projection_on_original"],
                                            row["original_over_full"],row["response_cosine"]],
                                           [abs(gain-1),gain-1,1/3,np.sign(gain)],atol=1e-12)


test()
pilot = sys.argv[1]=="pilot"
centre = np.asarray(json.loads(Path("target.json").read_text())["shifted_box"])*16384
np.testing.assert_array_equal(centre,[8224]*3)
fields = {}
geometry = {}
for key in (("q","n","l") if pilot else ("q","n","l","qs","ns")):
    fields[key],geometry[key] = read(key,centre.astype(int))
    np.testing.assert_allclose(geometry[key],geometry["q"],rtol=1e-10,atol=0)
if pilot:
    # Exact null with a common additive translation of both response fields.
    fields.update(qs=fields["q"]+1.,ns=fields["n"]+1.)
    archived = json.loads(Path("pilot.json").read_text())["gradient"]["128"]
rows = {}
for s in (1,4,16):
    row = summarize(**fields,s=s)
    if pilot:
        for tag,metric in (("increment","rms"),("varying_increment","residual_rms"),
                           ("second_difference","second_difference_rms")):
            np.testing.assert_allclose(row[tag]["original"],1000*archived[str(s)]["difference"][metric],
                                       rtol=1e-8,atol=1e-12)
            assert row[tag]["interaction_over_original"]<1e-7
        for result in row.values():
            for k in tuple(result):
                if k not in ("samples","original","full_contrast","original_over_full"):
                    del result[k]
    rows[s] = row
print(json.dumps(dict(mode=sys.argv[1],a=geometry["q"][0],dx_kpc=geometry["q"][1],
    units="m/s",width=128,centre=centre.tolist(),rows=rows),indent=2,allow_nan=False))
