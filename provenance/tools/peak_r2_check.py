"""Verify coverage of the entire initial tracer support, before any evolution."""
import json
from pathlib import Path
import sys
import numpy as np

from qumond_peak_zoom_registration import FIELDS, white, shift
from lcdm_g434_trace_density import grid
from lcdm_g434_displaced import membership, stencil_margin, clearance, targets

root = Path("zoom")
mode, = sys.argv[1:]
if mode=="compact":
    old = json.loads((root/"summary.json").read_text())
    assert old["site"]=="q_PP"
    point,last,radius = np.array([244,168,81]),14,2
elif mode=="wide":
    old = json.loads((root/"origin.json").read_text())
    point,last,radius = np.array(old["centre"]),11,old["radius"]
    assert point.tolist()==[15,226,88] and radius==12
else:
    raise ValueError(mode)
delta = shift(root/"q/music.log")
np.testing.assert_array_equal(delta,shift(root/"l/music.log"))
base = (point+delta)%256
idx = np.indices((2*radius+1,)*3).reshape(3,-1).T-radius
cells = base+idx[(idx**2).sum(1)<=radius**2]
assert len(cells)=={2:33,12:7153}[radius]
assert (cells>=0).all() and (cells<256).all()
if mode=="wide":
    for key,om in (("l",.315),("q",.0493017)):
        m,_ = grid(root/("tag_"+key)/"ic8/ic_pvar_00013",99,8,box_mpc_h=100.,omega_m=om)
        assert np.count_nonzero(m)==len(cells)
        assert (m.T[tuple(((cells-delta)%256).T)]==1).all()
original = white(root/"parent/wnoise_0008.bin")
for key in ("q","l"):
    np.testing.assert_array_equal(white(root/key/"work/wnoise_0008.bin"),
                                  np.roll(original,delta,axis=(0,1,2)))
del original

levels = {}
incoming = {}
for lev in range(8,last+1):
    factor = 2**(lev-8)
    layer = f"ics/level_{lev:03d}"
    h = np.fromfile(root/"l"/layer/"ic_refmap","<f4",count=9,offset=16)
    box = float(h[0])*2**lev*float(h[7])/100
    np.testing.assert_allclose(box,100.,rtol=1e-6)
    row = {}
    disp = []
    for key,om in (("q",.0493017),("l",.315)):
        folder = root/key/layer
        def read(name):
            return grid(folder/name,99,lev,box_mpc_h=100.,omega_m=om)
        mask,off = read("ic_refmap")
        assert np.isin(mask,[0,1]).all()
        if key=="q":
            qmask,qoff = mask,off
            row.update(shape=list(mask.shape[::-1]),marked=int(mask.sum(dtype=np.int64)),offset_xyz=off.tolist())
        else:
            np.testing.assert_array_equal(mask,qmask)
            np.testing.assert_array_equal(off,qoff)
            np.testing.assert_array_equal(mask,read("ic_pvar_00001")[0])
        names = list(FIELDS)
        if key=="l":
            names += ["ic_"+p+c for p in ("posc","velc") for c in "xyz"]
        else:
            assert not list(folder.glob("ic_*c?"))
        row[key] = {}
        for name in names:
            f,o = read(name)
            np.testing.assert_array_equal(o,off)
            assert f.shape==mask.shape and np.isfinite(f).all()
            rec = dict(min=float(f.min()),max=float(f.max()))
            if name=="ic_deltab":
                assert rec["min"]>-1
            if name.startswith("ic_posc"):
                disp.append(f)
            if lev==8:
                ref,_ = grid(root/"parent"/key/layer/name,99,8,box_mpc_h=100.,omega_m=om)
                expected = np.roll(ref,delta[::-1],axis=(0,1,2)).astype(float)
                rec["relative_rms"] = float(np.linalg.norm(f-expected)/np.linalg.norm(expected))
                del expected
            row[key][name] = rec
    levels[lev] = row
    if lev==last:
        break
    # All coarse samples whose displacement could reach a target voxel.
    reach = np.array([np.abs(p).max() for p in disp])*2**lev/box
    pad = np.ceil(reach+1).astype(int)
    lo = cells.min(0)*factor-pad
    hi = (cells.max(0)+1)*factor+pad
    assert (lo>=off).all() and (hi<=off+mask.shape[::-1]).all()
    sub = tuple(slice(i,j) for i,j in zip(lo-off,hi-off))
    candidates = np.argwhere(mask.T[sub]==0)+lo
    index = tuple((candidates-off).T[::-1])
    ends,_ = targets(candidates,np.stack([p[index] for p in disp],axis=-1),box,2**lev)
    dr = (ends//factor-base+128)%256-128
    hits = int(((dr**2).sum(axis=1)<=radius**2).sum())
    incoming[lev] = dict(candidates=len(candidates),possible_incoming=hits,guard_cells=pad.tolist())

assert levels[last]["marked"]==8*levels[last-1]["marked"]
distance = clearance(mask)
masses = {}
children = np.indices((factor,)*3).reshape(3,-1).T
miss = escaped = holes = 0
least = 2**last
peak = 0.
gas = [grid(root/b/layer/"ic_deltab",99,last,box_mpc_h=100.,omega_m=om)[0] for b,om in (("q",.0493017),("l",.315))]
totals = np.zeros(2)
for j in range(0,len(cells),max(1,262144//len(children))):
    xyz = (cells[j:j+max(1,262144//len(children)),None,:]*factor+children).reshape(-1,3)
    inside,marked = membership(mask,off,xyz,2**last)
    assert inside.all()
    holes += int((~marked).sum())
    ix = tuple((xyz-off).T[::-1])
    totals += [len(xyz)+x[ix].sum(dtype=float) for x in gas]
    end,motion = targets(xyz,np.stack([a[ix] for a in disp],axis=-1),box,2**last)
    escaped += int((~membership(mask,off,end,2**last)[1]).sum())
    margin = stencil_margin(distance,off,xyz,motion,2**last)
    miss += int((margin<0).sum())
    least = min(least,int(margin.min()))
    peak = max(peak,float(np.abs(motion).max()))
check = dict(radius_parent=radius,particles=len(cells)*factor**3,centre_misses=escaped,cic_misses=miss,
             min_spare_layers=least,peak_axis_displacement_cells=peak,coarse=incoming,
             possible_incoming=sum(d["possible_incoming"] for d in incoming.values()))
if mode=="compact":
    prev, = json.loads((root/"clearance.json").read_text())["apertures"]
    assert json.loads(json.dumps(check))==prev
    for lev in levels:
        for k in ("shape","marked"):
            assert levels[lev][k]==old["levels"][str(lev)][k]
n = (256**3-1)//7 + sum(levels[i]["marked"] for i in range(8,last))
report = dict(mode=mode,original_xyz=point.tolist(),shift_xyz=delta.tolist(),shifted_box=((base+.5)/256).tolist(),
              tagged_parents=len(cells),unmarked_children=holes,clearance=check,physical_oct_estimate=n,
              mean_density_over_cosmic=dict(zip("ql",totals/check["particles"])),levels=levels)
print(json.dumps(report,indent=2,allow_nan=False),flush=True)
assert holes==miss==escaped==check["possible_incoming"]==0 and least>=1
