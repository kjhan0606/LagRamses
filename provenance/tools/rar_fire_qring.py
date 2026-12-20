"""Azimuthal mean of the inward DM acceleration in three stellar principal planes."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.special import ellipk, ellipe

sys.path.insert(0, ".")
from census import Snapshot
from probe import PARTS

ORDERS = (0, 2, 4, 8, 16, 32)
RADII = (1., 3., 6., 12., 20.)
AXES = ("short", "middle", "long")


def ring(r2, height, R, eps):
    # R^2 times the azimuth-averaged inward force per Gm.
    s = np.sqrt(np.maximum(0., r2-height**2))
    high = r2+R*R+eps*eps+2*R*s
    low = (s-R)**2+height**2+eps*eps
    p = 4*R*s/high
    return R/(np.pi*np.sqrt(high)) * (ellipk(p)+(R*R-r2-eps*eps)*ellipe(p)/low)


def multipoles(grid, r, mu, mass, order):
    # Sort particles into shells once. Bin their exact radial moments,
    # including those exterior to the last evaluation radius.
    idx = np.searchsorted(grid, r)
    assert np.all(r > 0) and np.all(abs(mu) < 1+1.e-12)
    n = len(grid)
    def bins(w):
        return np.bincount(idx, weights=w, minlength=n+1)
    result = np.empty((order//2+1,n))
    result[0] = bins(mass).cumsum()[:-1]
    past, cur, zero = 1., mu, 1.
    for l in range(2,order+1):
        past, cur = cur, ((2*l-1)*mu*cur - (l-1)*past)/l
        if l % 2:
            continue
        zero *= -(l-1)/l
        w = zero*mass*cur
        rl = r**l
        inner = bins(w*rl).cumsum()[:-1]/grid**l
        outer = bins(w/(rl*r))[::-1].cumsum()[::-1][1:] * grid**(l+1)
        result[l//2] = (l+1)*inner - l*outer
    assert np.isfinite(result).all()
    return result


def checks():
    # Compare the integral and expansion independently with an angular sum.
    theta = 2*np.pi*np.arange(16384)/16384
    for s,z in [(0.,.3),(.35,.25),(2.8,.13),(1.1,-.45),(.42,-.4)]:
        r2 = np.array([s*s+z*z])
        for eps in (0.,.02):
            brute = np.mean((1-s*np.cos(theta))/(1+r2[0]-2*s*np.cos(theta)+eps**2)**1.5)
            np.testing.assert_allclose(ring(r2,z,1.,eps),brute,atol=2.e-14,rtol=1.e-13)
        if abs(s-1.)>.5:
            field = multipoles(np.ones(1),np.sqrt(r2),z/np.sqrt(r2),np.ones(1),32)
            np.testing.assert_allclose(field.sum(),ring(r2,z,1.,0.),rtol=1.e-7,atol=1.e-7)
    # The quadrupole vanishes when averaged over three orthogonal normals.
    x = np.array([[1.,2.,3.],[2.,0.,1.],[-.5,0.,.4]])
    r = np.linalg.norm(x,axis=1)
    q = [multipoles(np.array([1.,3.,5.]),r,d/r,np.ones(3),2)[1] for d in x.T]
    np.testing.assert_allclose(np.sum(q,axis=0),0.,atol=1.e-14)
    print("RING_KERNEL_VERIFIED",flush=True)


def main():
    checks()
    meta = json.loads(Path("metadata.json").read_text())
    host = json.loads(Path("host.json").read_text())
    reference = np.load("enclosed.npz",allow_pickle=False)
    grid = reference["radius"]
    center = np.asarray(meta["center"])
    np.testing.assert_array_equal(center,host["center_ckpc"])
    h, a, box = host["h"],host["scale_factor"],host["box_ckpc"]
    assert host["particles"]["coarse"]["closest_kpc"]>174
    pins = {}
    with open("probe.tsv") as f:
        for url,tag,size,*_ in csv.reader(f,delimiter="\t",quoting=csv.QUOTE_NONE):
            assert pins.setdefault(url,(tag,int(size)))==(tag,int(size))
    def blocks(num, log):
        for url, part in zip(PARTS,meta["parts"],strict=True):
            n = part["counts"][num]
            if not n:
                continue
            print(num,url,n,flush=True)
            with Snapshot(url,log,3*1024**3) as s, h5py.File(s,"r") as f:
                assert url==part["url"] and pins[url]==(s.etag,s.size)
                np.testing.assert_array_equal(f["Header"].attrs["NumPart_ThisFile"],part["counts"])
                g = f[f"PartType{num}"]
                for i in range(0,n,524288):
                    sl = slice(i,i+524288)
                    x = g["Coordinates"][sl].astype(float)/h-center
                    x = (x-box*np.rint(x/box))*a
                    m = g["Masses"][sl].astype(float)*(1.e10/h)
                    r = np.linalg.norm(x,axis=1)
                    assert np.isfinite(r).all() and np.isfinite(m).all() and m.min()>0
                    yield x,r,m
    shape = np.zeros((3,3))
    seen = stars = inside = 0
    measures = np.zeros((3,17,len(grid)))
    direct = np.zeros((3,len(RADII),2))
    with open("ranges.tsv","x") as ledger:
        for x,r,m in blocks(4,ledger):
            use = r<=5.
            stars += int(use.sum())
            shape += (x[use].T*m[use]) @ x[use]
            seen += len(m)
        assert seen==host["particles"]["star"]["snapshot_n"] and stars>1000
        vals, axes = np.linalg.eigh(shape)
        assert vals.min()>0
        np.testing.assert_allclose(axes.T@axes,np.eye(3),atol=1.e-14)
        seen = 0
        for x,r,m in blocks(1,ledger):
            seen += len(m)
            use = r<=174.
            if not use.any():
                continue
            inside += int(use.sum())
            x,r,m = x[use],r[use],m[use]
            heights = x@axes
            for j,z in enumerate(heights.T):
                measures[j] += multipoles(grid,r,z/r,m,32)
                for t,R in enumerate(RADII):
                    for k,eps in enumerate((.02,.04)):
                        direct[j,t,k] += np.dot(m,ring(r*r,z,R,eps))
    assert (seen,inside)==tuple(host["particles"]["dm"][k] for k in ("snapshot_n","n_inside"))
    np.testing.assert_allclose(measures[:,0],np.broadcast_to(reference["dm_mass"],(3,len(grid))),rtol=1.e-10)
    np.testing.assert_allclose(measures[:,1].sum(axis=0)/np.maximum(1.,reference["dm_mass"]),0.,atol=1.e-10)
    masses = measures.cumsum(axis=1)[:,np.array(ORDERS)//2]
    assert np.isfinite(direct).all() and direct.min()>0
    np.savez_compressed("rings.npz",radius=grid,order=ORDERS,normals=AXES,equivalent=masses)
    summary = dict(axes=axes.tolist(),values=vals.tolist(),stellar_count=stars,dm_count=inside,
                   source_limit_kpc=174,stellar_limit_kpc=5,normal_order=AXES)
    Path("geometry.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    with open("forces.csv","x") as f:
        out = csv.writer(f,lineterminator="\n")
        out.writerow(["normal","R_kpc","direct20","direct40"]+[f"l{l}" for l in ORDERS])
        for j,label in enumerate(AXES):
            for t,R in enumerate(RADII):
                i = np.searchsorted(grid,R)
                assert grid[i]==R
                out.writerow([label,R,*direct[j,t],*masses[j,:,i]])
    print("M11Q_RING_FORCE_VERIFIED",flush=True)


if __name__=="__main__":
    main()
