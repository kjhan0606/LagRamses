"""Measure intrinsic and numerical rotation-curve structure on the same NGC 2403 rings."""
import csv
import json
from pathlib import Path

import numpy as np
from peak_fr02_amr import KPC, L, T, r, weights

n = 2048
angles = 2*np.pi*np.arange(n)/n
unit = np.column_stack([np.cos(angles), np.sin(angles)])
points = (r[:,None,None]*unit).reshape(-1,2)
sigma = min(json.loads(Path("errors.json").read_text())["sigma_dex"].values())


def sample(path, level, restricted):
    # Opposite sides of each x interface have distinct y centres. First
    # interpolate down the actual columns and only then interpolate in x.
    a = np.loadtxt(path)
    assert a.shape[1]==9 and np.isfinite(a).all()
    a[:,:3] *= L/KPC
    h = L/KPC/2**level
    a = a[np.max(abs(a[:,:2]),axis=1)<2.95]
    a = a[np.lexsort((a[:,2],a[:,1],a[:,0]))].reshape(-1,2,9)
    np.testing.assert_array_equal(a[:,0,:2],a[:,1,:2])
    xx, start = np.unique(a[:,0,0],return_index=True)
    widths = np.where((abs(xx)>2) & restricted, 2*h, h)
    np.testing.assert_allclose(np.diff(xx),.5*(widths[1:]+widths[:-1]),rtol=1e-12)
    if restricted:
        assert set(widths)=={h,2*h}
        np.testing.assert_allclose([min(xx[widths==h])-h/2,max(xx[widths==h])+h/2],[-2,2],atol=1e-10)
    j = np.searchsorted(xx,points[:,0])
    assert j.min()>0 and j.max()<len(xx)
    t = (points[:,0]-xx[j-1])/(xx[j]-xx[j-1])
    grad = np.zeros((len(points),4))
    for i, col in enumerate(np.split(a,start[1:])):
        yy = col[:,0,1]
        np.testing.assert_allclose(np.diff(yy),widths[i],rtol=1e-12)
        np.testing.assert_allclose(col[:,:,2]/widths[i],np.tile([-.5,.5],(len(col),1)))
        assert yy.min()<-r.max() and yy.max()>r.max()
        v = col[:,:,3:7].mean(axis=1)
        for side, factor in ((j-1,1-t),(j,t)):
            mask = side==i
            if mask.any():
                grad[mask] += factor[mask,None]*np.stack([np.interp(points[mask,1], yy, g) for g in v.T],axis=1)
    radial = np.einsum("raij,aj->rai",grad.reshape(len(r),n,2,2),unit)*L/T**2
    assert np.isfinite(radial).all() and radial.min()>0
    return radial*r[:,None,None]*KPC/1e10


def measure(v2, halo):
    # Identical physical windows for QUMOND, baryons and the smooth halo.
    b,q = v2.transpose(2,0,1)
    speed = np.sqrt(np.array([b,q,b+halo[:,None]]))
    contrasts = np.einsum("r,mra->ma",weights,np.log10(speed**2/r[None,:,None]))
    return speed, contrasts[1]-contrasts[2]


def windows(v2):
    for m in (64,1024,2048):
        yield "median"+str(m),np.median(v2[:,::n//m],axis=1,keepdims=True)
    yield "annulus",v2.mean(axis=1,keepdims=True)
    pair = (v2[:,:n//2]+v2[:,n//2:])/2
    yield "diameter", pair
    k = n//16
    x = np.pad(pair,((0,0),(k,k),(0,0)),mode="wrap")
    s = np.lib.stride_tricks.sliding_window_view(x,2*k+1,axis=1)
    yield "sectors45",(s.sum(axis=-1)-.5*(s[...,0]+s[...,-1]))/(2*k)


if __name__ == "__main__":
    rows, curves = [], {}
    for folder in sorted(Path(".").glob("wide_*")):
        _, mass, lev = folder.name.split("_")
        restricted = Path("cross_"+mass+"_"+lev)
        original = json.loads((folder/"measurement.json").read_text())
        assert original["ml"]==float(mass) and original["dx_pc"]==64000/2**int(lev)
        np.testing.assert_array_equal(original["radii_kpc"],r)
        b,_,h = np.array(original["uniform_kms"])
        halo = h*h-b*b
        assert np.all(halo>0)
        full = sample(folder/"plane.txt",int(lev),False)
        cut = sample(restricted/"plane.txt",int(lev),True)
        fw = dict(windows(full))
        for label, values in windows(cut):
            orig, reference = measure(fw[label],halo)
            changed, gap = measure(values,halo)
            if label in ("median64","median1024"):
                entry, = [x for x in original["measurements"]
                          if x["gradient"]=="native" and x["angles"]==int(label[6:])]
                np.testing.assert_allclose(orig[:,:,0],entry["kms"],rtol=1.e-11)
                np.testing.assert_allclose(reference[0],entry["gap_dex"],rtol=0,atol=1.e-13)
            change = gap-reference
            assert np.isfinite(change).all()
            k = int(np.argmax(abs(change)))
            key = f"ml{mass}_L{lev}_{label}"
            curves[key] = np.array([reference,gap,change])
            rows.append(dict(ml=mass,pc=original["dx_pc"],window=label,wide_mean_dex=reference.mean(),
                             cross_mean_dex=gap.mean(),min_cross_dex=gap.min(),max_cross_dex=gap.max(),
                             max_abs_shift_dex=abs(change[k]),shift_over_wide_median=abs(change[k])/abs(
                                 original["measurements"][0]["gap_dex"]),
                             shift_over_min_sigma=abs(change[k])/sigma,
                             sign_flips=np.mean(reference*gap<0),max_shift_angle_deg=k*360/n if len(gap)>1 else "",
                             max_baryon_kms=abs(changed[0]-orig[0]).max(),
                             max_qumond_kms=abs(changed[1]-orig[1]).max(),
                             max_nfw_kms=abs(changed[2]-orig[2]).max()))
    assert len(rows)==6*int(Path("count.txt").read_text())
    with open("windows.csv","x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    np.savez_compressed("angles.npz",**curves)
