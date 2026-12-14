"""Retrospective curvature sensitivity across native radii, without velocity selection."""
import csv
from itertools import product
from pathlib import Path
import numpy as np

from ngc2403_external_halo import dm_v2
from ngc2403_radial_contrast import STRIDES, contrast_weights


def intervals(q, n):
    """Rows are numerical choices, columns in n are physical halo choices."""
    if q.ndim!=1 or n.ndim!=2 or n.shape[0]!=len(q) or not np.isfinite(n).all() or not np.isfinite(q).all():
        raise ValueError("Invalid paired contrasts")
    matched = q[:,None]-n
    lo,hi = float(q.min()-n.max()),float(q.max()-n.min())
    return dict(matched_min_dex=matched.min(),matched_max_dex=matched.max(),
                crossed_min_dex=lo,crossed_max_dex=hi,
                signed_margin_dex=lo if lo>1.e-12 else hi if hi< -1.e-12 else 0.)


def scan(r, q, baryon2, dark2):
    if (r.ndim!=1 or len(r)<3 or np.any(np.diff(r)<=0) or q.shape!=baryon2.shape
            or q.shape!=(7,len(r)) or dark2.shape!=(9,len(r))
            or any(not np.all(np.isfinite(x)&(x>0)) for x in (r,q,baryon2,dark2))):
        raise ValueError("Invalid force scan")
    # log R cancels in each curvature. Avoid mixing baryons across the three radii.
    lq = 2*np.log10(q)
    ln = np.log10(baryon2[:,None,:]+dark2[None,:,:])
    for stride in STRIDES:
        indices, weights = contrast_weights(np.log10(r),stride)
        for idx,w in zip(indices,weights):
            a,b = lq[:,idx]@w, ln[:,:,idx]@w
            row = dict(stride=stride,inner_kpc=r[idx[0]],middle_kpc=r[idx[1]],outer_kpc=r[idx[2]])
            for name,k in (("mesh",[0,1,2]),("box",[1,3,4,5,6]),("union",list(range(7)))):
                row.update({name+"_"+field:value for field,value in intervals(a[k],b[k]).items()})
            gap = a-b[:,4]
            row.update(nominal_64_512_dex=gap[1],nominal_256_2048_dex=gap[-1],
                       mesh_last_shift_dex=gap[2]-gap[1],box_last_shift_dex=gap[-1]-gap[-2])
            yield row


def run(folder):
    def read(path):
        return np.genfromtxt(folder/path,names=True,delimiter=",",dtype=None,encoding="utf-8")
    profiles = read("inputs/halo.csv")
    profiles = profiles[profiles["distance_mpc"]==3.16]
    profiles.sort(order=["stellar_offset_dex","c_offset_dex"])
    if list(zip(profiles["stellar_offset_dex"],profiles["c_offset_dex"]))!=list(product((-.15,0,.15),(-.11,0,.11))):
        raise ValueError("Incomplete photometric halo grid")
    mesh,ref,box = map(read,("resolution_rings.csv","inputs/photometric.csv","inputs/boxes.csv"))
    rows = []
    for ml in (.5,.7):
        g,h = mesh[mesh["stellar_ml"]==ml],ref[ref["stellar_ml"]==ml]
        r = g["radius_kpc"]
        if len(r)!=64:
            raise ValueError("Expected 64 registered radii")
        np.testing.assert_array_equal(r,h["radius_kpc"])
        dark = np.stack([dm_v2(r,x["dmo_m200c_msun"],x["r200c_kpc"],x["concentration"]) for x in profiles])
        np.testing.assert_allclose(h["vbar"]**2+dark[4],h["vnfw"]**2,rtol=1.e-11)
        q = [g[f"qumond_{m}"] for m in (256,512,1024)]
        b = [g[f"photometric_nfw_{m}"]**2-dark[4] for m in (256,512,1024)]
        for side in (64,96,128,192,256):
            f = box[(box["stellar_ml"]==ml)&(box["model"]=="vqumond")&(box["box_kpc"]==side)]
            f.sort(order="radius_kpc")
            np.testing.assert_array_equal(f["radius_kpc"],r)
            vb2 = h["vbar"]**2*f["gbar_m_s2"]/h["gbar_m_s2"]
            if side==64:
                np.testing.assert_allclose([q[1],np.sqrt(b[1])],[f["vmodel_km_s"],np.sqrt(vb2)],atol=1.e-5,rtol=0.)
            else:
                q.append(f["vmodel_km_s"])
                b.append(vb2)
        rows.extend(dict(stellar_ml=ml,**row) for row in scan(r,np.stack(q),np.stack(b),dark))
    with (folder/"native_gaps.csv").open("x",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    run(Path.cwd())
