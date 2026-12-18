"""Velocity increments at fixed comoving sites, in physical km/s."""
import json
from pathlib import Path
import sys
import h5py
import numpy as np
from peak_common_increment import control, measure, physical_units, M_PER_KPC, load_leaves
from qumond_peak_zoom_registration import cube

centre = np.array(json.loads(Path("target.json").read_text())["shifted_box"]) * 16384
np.testing.assert_array_equal(centre, [8224]*3)
width = 128
depth = np.full((width,)*3, 6, dtype=np.int8)


def crop(field, origin):
    start = centre.astype(int) - origin - width//2
    assert (start >= 0).all() and (start+width <= field.shape).all()
    return field[tuple(slice(x,x+width) for x in start)].astype(float)


def seed(branch):
    fields = []
    for name in ("refmap","velbx","velby","velbz"):
        raw,h = cube(Path(branch)/"ic14"/("ic_"+name))
        offset = np.array(h[4:7])/h[3]
        np.testing.assert_allclose(offset, np.rint(offset), atol=.002, rtol=0)
        np.testing.assert_allclose([h[7],h[8],h[10],h[11]],
                                   [.01,.315 if branch=="l" else .0493017,67.36,.0493017],rtol=1e-6)
        field = crop(raw.T, np.rint(offset).astype(int))
        assert np.isfinite(field).all()
        if name=="refmap":
            assert (field>.5).all()
            header=h
        else:
            assert h==header
            fields.append(field)
    return np.array(fields), h[7]


def snapshot(branch):
    path = Path(branch)/"output_00001/data_00001.h5"
    f,mask,x,a = load_leaves(branch,path,"velocity")
    assert crop(mask,x).all()
    with h5py.File(path) as h:
        attrs = h["header"].attrs
        units = physical_units(path,a,*(attrs[k].item() for k in ("boxlen_ini","h0","omega_m")))
    return np.array([crop(v,x) for v in f])*units.box_kpc*M_PER_KPC/units.time_seconds/1000, a


def compare(q,l,label):
    out = {}
    for sep in (1,4,16):
        row = measure(q,l,depth,sep,label)["6"]
        assert row["pairs"]==3*(width-sep)*width**2
        assert abs(row["cosine"])<=1+1e-12
        out[str(sep)]=row
    return out


control()
initial,a0 = seed("q")
other,b0 = seed("l")
assert a0==b0
report = dict(initial_a=a0, centre=centre.tolist(), width=width,
              seed=compare(initial,other,"lcdm"), units="km/s")
if sys.argv[1]!="initial":
    q,a = snapshot("q")
    l,b = snapshot("l")
    np.testing.assert_allclose(a,b,atol=0,rtol=1e-11)
    report.update(final_a=a, evolved=compare(q,l,"lcdm"),
                  q_change=compare(q-initial*(a0/a),initial*(a0/a),"redshifted_seed"),
                  l_change=compare(l-other*(b0/b),other*(b0/b),"redshifted_seed"),
                  residual=compare(q-initial*(a0/a),l-other*(b0/b),"lcdm"))
    report["scope"]="Eulerian change relative to free redshifting includes advection, pressure and numerical effects."
print(json.dumps(report,indent=2,allow_nan=False))
