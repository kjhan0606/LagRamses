"""Measure the change in the common CDM population before time integration."""
from lcdm_g434_displaced import targets
from pathlib import Path
import json
import numpy as np
from lcdm_g434_trace_density import grid
from lcdm_g434_displaced import clearance
from qumond_peak_zoom_registration import shift

def read(folder, b, level, key):
    return grid(Path(folder,b,"ics",f"level_{level:03d}","ic_"+key),99,level,
                box_mpc_h=100.,omega_m=.315 if b=="l" else .0493017)

def compare(x,y):
    u = x-x.mean(axis=0)
    v = y-y.mean(axis=0)
    def rms(d):
        return np.sqrt(np.mean(np.sum(d*d,axis=1)))
    return dict(old=rms(u),new=rms(v),change=rms(v-u),fraction=rms(v-u)/rms(u),
                cosine=np.sum(u*v)/np.sqrt(np.sum(u*u)*np.sum(v*v)),
                mean_shift=(y-x).mean(axis=0).tolist())

paths = ["zoom/original","zoom"]
offsets = np.stack([shift(Path(s,"l/music.log")) for s in paths])
mask,origin = read(paths[0],"l",13,"refmap")
ij = np.argwhere(mask)
assert len(ij)==1124135
depth = clearance(mask)[tuple(ij.T)]
coarse = ij[:,::-1]+origin
fine = (coarse[:,None,:]*2+np.indices((2,)*3).reshape(3,-1).T).reshape(-1,3)
assert len(fine)==8993080
old_parent = (coarse//32-offsets[0]+128-[15,226,88])%256-128
central = np.sum(old_parent**2,axis=1)<=1
assert central.sum()*8 == 7*64**3
regions = dict(all=depth>=0,edge=depth<2,interior=depth>=16,central=central)

np.testing.assert_array_equal(offsets[0], offsets[1])
gas = json.loads(Path("gas.json").read_text())
assert gas["shift"] == offsets.tolist()


def particles(folder):
    flag, off = read(folder, "l", 14, "refmap")
    p = fine - off
    assert (p >= 0).all() and (p < flag.shape[::-1]).all()
    idx = tuple(p.T[::-1])
    assert (flag[idx] == 1).all()
    header = Path(folder, "l/ics/level_014/ic_poscx")
    h = np.fromfile(header, "<f4", count=9, offset=16)
    box = float(h[0])*16384*float(h[7])/100
    np.testing.assert_allclose(box, 100., rtol=1.e-6)
    def vector(name):
        x = np.empty((len(fine), 3))
        for i, axis in enumerate("xyz"):
            a, origin = read(folder, "l", 14, name+axis)
            np.testing.assert_array_equal(origin, off)
            x[:, i] = a[idx]
        assert np.isfinite(x).all()
        return x
    end, displacement = targets(fine, vector("posc"), box, 16384)
    return displacement, vector("velc"), end


def deposit(disp, lower, shape):
    mass = np.zeros(shape)
    for start in range(0, len(fine), 262144):
        s = slice(start, start + 262144)
        base = np.floor(disp[s]).astype(int)
        frac = disp[s] - base
        loc = fine[s] - lower + base
        assert (loc >= 0).all() and (loc + 1 < shape).all()
        for corner in np.ndindex(2, 2, 2):
            weight = np.where(corner, frac, 1.-frac).prod(axis=1)
            np.add.at(mass, tuple((loc + corner).T), weight)
    np.testing.assert_allclose(mass.sum(), len(fine), rtol=1.e-13)
    return mass


(x, vx, ex), (y, vy, ey) = map(particles, paths)
pad = int(np.ceil(max(abs(x).max(), abs(y).max()))) + 2
lower = fine.min(0) - pad
shape = fine.max(0) + pad - lower + 1
assert (lower >= 0).all() and (lower + shape <= 16384).all()
assert int(np.prod(shape)) < 128_000_000
a, b = (deposit(v, lower, shape) for v in (x, y))
diff = b-a
total = np.sum(np.abs(diff)) / (2*len(fine))
assert 0 <= total <= 1
loc = tuple((fine-lower).T)
old, new = a[loc], b[loc]
report = dict(shift=offsets.tolist(), common_sites=len(fine), pad=pad,
              total_variation_common_cic_mass=total, regions={})
for k, use in regions.items():
    sub = use.repeat(8)
    assert int(sub.sum()) == gas["regions"][k]["cells"]
    delta = y[sub]-x[sub]
    norm = np.linalg.norm(delta, axis=1)
    report["regions"][k] = dict(
        cells=int(sub.sum()), displacement_cells=compare(x[sub], y[sub]),
        rms_shift_cells=np.sqrt(np.mean(norm**2)),
        p99_shift_cells=np.quantile(norm, .99), max_shift_cells=norm.max(),
        changed_cell=np.mean(np.any(ex[sub] != ey[sub], axis=1)),
        changed_stencil=np.mean(np.any(np.floor(x[sub]) != np.floor(y[sub]), axis=1)),
        velocity_kms=compare(vx[sub], vy[sub]),
        common_cic=compare(old[sub, None], new[sub, None]))
print(json.dumps(report, indent=2, allow_nan=False))
