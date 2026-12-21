"""Measure two physical zoom regions at their own sampling and account for buffers."""
import json
from pathlib import Path
import sys
import numpy as np
from lcdm_g434_trace_density import grid
from lcdm_g434_displaced import clearance, membership, stencil_margin, targets
from peak_r2_capacity import hierarchy
from qumond_peak_zoom_registration import shift, white

zoom = Path("zoom")
mode = sys.argv[1]
prior = json.loads(Path("previous.json").read_text())
last = {"replay":11,"pilot":14,"ellipsoid":14}[mode]
centre = np.array(prior["original_xyz"])
delta = shift(zoom/"q/music.log")
np.testing.assert_array_equal(delta,shift(zoom/"l/music.log"))
base = (centre+delta)%256
assert centre.tolist()==[15,226,88]
original = white(zoom/"parent/wnoise_0008.bin")
np.testing.assert_array_equal(white(zoom/"q/work/wnoise_0008.bin"),np.roll(original,delta,axis=(0,1,2)))
del original


def layer(i):
    return zoom/f"l/ics/level_{i:03d}"


def read(i,field):
    return grid(layer(i)/("ic_"+field),99,i,box_mpc_h=100.)


def shifts(i,off):
    h = np.fromfile(layer(i)/"ic_poscx","<f4",count=9,offset=16)
    box = float(h[0])*2**i*float(h[7])/100
    np.testing.assert_allclose(box,100.,rtol=1.e-6)
    xyz = []
    for axis in "xyz":
        v,o = read(i,"posc"+axis)
        np.testing.assert_array_equal(o,off)
        xyz.append(v)
    return xyz,box


def active(i):
    # Parents flagged at i-1 create all eight children at i. The i mask
    # requests the NEXT split, so it does not describe the active i region.
    flag, parent = read(i-1,"refmap")
    fine, lower = read(i,"refmap")
    begin = lower-2*parent
    end = begin+fine.shape[::-1]
    assert (begin%2==0).all() and (end%2==0).all()
    assert (begin>=0).all() and (end<=2*np.array(flag.shape[::-1])).all()
    cut = flag[tuple(slice(a//2,b//2) for a,b in zip(begin[::-1],end[::-1]))]
    mask = cut.repeat(2,0).repeat(2,1).repeat(2,2)
    assert mask.shape==fine.shape and np.count_nonzero(mask)==8*np.count_nonzero(flag)
    assert (fine<=mask).all()
    if i==last:
        np.testing.assert_array_equal(mask,fine)
    return mask,lower


def incoming(i,points):
    # Use a conservative superset of unsplit samples at lower levels.
    flags,off = read(i,"refmap")
    disp,box = shifts(i,off)
    f = 2**(i-8)
    pad = np.ceil(np.array([np.max(abs(p)) for p in disp])*2**i/box+1).astype(int)
    lo = np.maximum(points.min(0)*f-pad,off)
    hi = np.minimum((points.max(0)+1)*f+pad,off+flags.shape[::-1])
    assert (hi>lo).all()
    use = tuple(slice(a,b) for a,b in zip(lo-off,hi-off))
    xyz = np.argwhere(flags.T[use]==0)+lo
    ix = tuple((xyz-off).T[::-1])
    raw = np.stack([v[ix] for v in disp],axis=1)
    ends,_ = targets(xyz,raw,box,2**i)
    # The traced region need not be spherical. Test the actual parent addresses.
    assert np.all(points.min(0)*f>=pad) and np.all((points.max(0)+1)*f+pad<=2**i)
    occupied = np.ravel_multi_index(points.T,(256,)*3)
    arrived = np.ravel_multi_index(((ends//f)%256).T,(256,)*3)
    return dict(candidates=len(xyz),possible_incoming=int(np.isin(arrived,occupied).sum()),
                guard_cells=pad.tolist())


def check(i,r):
    f = 2**(i-8)
    if r is None:
        original = np.loadtxt("source.csv",skiprows=1,delimiter=",",dtype=int)
        assert original.shape==(50,3) and len(np.unique(original,axis=0))==50
        points = (original+delta)%256
    else:
        offsets = np.indices((2*r+1,)*3).reshape(3,-1).T-r
        points = base+offsets[(offsets**2).sum(1)<=r*r]
        assert len(points)=={1:7,12:7153}[r]
    mask, off = active(i)
    disp,box = shifts(i,off)
    dist = clearance(mask)
    children = np.indices((f,)*3).reshape(3,-1).T
    chunk = max(1,262144//len(children))
    peak = misses = escaped = holes = 0
    least = 2**i
    for j in range(0,len(points),chunk):
        xyz = (points[j:j+chunk,None,:]*f+children).reshape(-1,3)
        inside,marked = membership(mask,off,xyz,2**i)
        assert inside.all()
        holes += int((~marked).sum())
        ix = tuple((xyz-off).T[::-1])
        moved,displacement = targets(xyz,np.stack([a[ix] for a in disp],axis=1),box,2**i)
        escaped += int((~membership(mask,off,moved,2**i)[1]).sum())
        gap = stencil_margin(dist,off,xyz,displacement,2**i)
        misses += int((gap<0).sum())
        least = min(least,int(gap.min()))
        peak = max(peak,float(np.abs(displacement).max()))
    coarse = {str(j):incoming(j,points) for j in range(8,i)}
    result = dict(radius_parent=r,particles=len(points)*f**3,centre_misses=escaped,
                  cic_misses=misses,min_spare_layers=least,peak_axis_displacement_cells=peak,
                  coarse=coarse,possible_incoming=sum(v["possible_incoming"] for v in coarse.values()))
    return dict(pre_split_samples=int(np.count_nonzero(mask)),holes=holes,clearance=result)


def capacity():
    root = Path("layout/l")
    root.mkdir(parents=True)
    cfg = dict(finest_ic=last,box_mpc_h=100.)
    for i in range(8,last+1):
        mask,_ = read(i,"refmap")
        cfg[str(i)] = dict(marked_cells=int(np.count_nonzero(mask)))
        folder = root/f"ic{i}"
        folder.mkdir()
        (folder/"ic_pvar_00013").symlink_to((layer(i)/"ic_refmap").resolve(strict=True))
    (root/"matched.json").write_text(json.dumps(cfg))
    return hierarchy(root.parent)


report = dict(mode=mode,shift=delta.tolist(),wide=check(11,12),budget=capacity())
if mode=="replay":
    assert report["wide"]["clearance"]==prior["clearance"]
    assert json.loads(json.dumps(report["budget"]))==json.loads(Path("cost.json").read_text())["wide"]
else:
    report["central"] = check(14,1)
if mode=="ellipsoid":
    report["source"] = check(14,None)
    assert report["source"]["clearance"]["particles"]==50*64**3
    # Compare masks in the original (unshifted) coordinate system.
    oldshift = shift(zoom/"original/l/music.log")
    overlap = {}
    for i in (10,13):
        path = zoom/f"original/l/ics/level_{i:03d}/ic_refmap"
        original,off = grid(path,99,i,box_mpc_h=100.)
        current,start = read(i,"refmap")
        xyz = np.argwhere(original.T)+off+(delta-oldshift)*2**(i-8)
        covered = membership(current,start,xyz,2**i)[1]
        overlap[i+1] = dict(old=int(len(xyz)),new=int(np.count_nonzero(current)),missing=int((~covered).sum()))
    report["previous_grids"] = overlap
print(json.dumps(report,indent=2,allow_nan=False),flush=True)
if mode=="ellipsoid":
    assert all(d["missing"]==0 for d in overlap.values())
for name in (("wide","central","source") if mode=="ellipsoid" else ("wide","central") if mode=="pilot" else ("wide",)):
    item = report[name]
    s = item["clearance"]
    assert item["holes"]==s["centre_misses"]==s["cic_misses"]==s["possible_incoming"]==0
    assert s["min_spare_layers"]>=1
