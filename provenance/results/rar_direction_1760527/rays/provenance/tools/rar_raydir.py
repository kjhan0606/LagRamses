"""Common-point direction constraint on four existing lagRamses force grids."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ngc2403_lagr_rar import BASE, CM_PER_KPC, read_uniform, trilinear
from ngc2403_vertical import RUNS
from rar_direction import ratio


def ratio_closed(q):
    if q==1:
        return 1.
    e = np.sqrt(1.-q*q)
    vertical = (1.-q*np.arccos(q)/e)/(e*e)
    return 2*vertical/(1.-vertical)


def limits(r,z,xy):
    # At each ray the signed inequality is affine in Newtonian M/L.
    # Keep both endpoints for each of the two nonlinear QUMOND cases.
    X,Y = xy
    assert min(X) > 0 and min(Y) > 0
    return r*Y/(z*X)


def main():
    if not __debug__:
        raise ValueError("Check assertions")
    root=Path(__file__).resolve().parents[1]/"results/ngc2403_vertical_grids_1751178"
    grids = []
    for tag in ("05","07"):
        g = json.loads((root/f"grids_ml{tag}.json").read_text())
        row, = [v for v in g["grids"] if v["box_kpc"]==64 and v["cell_kpc"]==.125]
        grids.append(row)
    s = np.array(grids[0]["spherical_radii_kpc"])
    heights = np.array([.5,1.])
    assert len(s)==64 and np.all(s>max(heights))
    z = np.r_[heights,-heights][:,None,None]
    phi = np.arange(64)*2*np.pi/64.
    R = np.sqrt(s[None,:,None]**2-z*z)
    xyz = np.stack(np.broadcast_arrays(R*np.cos(phi),R*np.sin(phi),z),axis=-1)
    fields = {}
    meta = {}
    delta = []
    for g,(tag,(name,hn,hq)) in zip(grids,RUNS.items(),strict=True):
        run=BASE/"runs"/name
        assert (run/"COMPLETE").is_file() and not (run/"FAILED").exists()
        for law,sha in (("newtonian",hn),("qumond",hq)):
            key=law+tag
            field,m = read_uniform(run/law,oct_block=65536)
            assert m["snapshot_sha256"]==sha and m["nmesh"]==512 and m["boxlen_code"]==1.
            assert abs(m["dx_kpc"]-.125)<1.e-12
            pts=.5+xyz.reshape(-1,3)*CM_PER_KPC/m["unit_length_cm"]
            force=trilinear(field,pts,1.).T.reshape(xyz.shape)*m["unit_length_cm"]/m["unit_time_s"]**2/100.
            del field
            x = -force[...,0]*np.cos(phi)-force[...,1]*np.sin(phi)
            y = -force[...,2]*np.sign(z)
            meta[key] = m
            for a,component in ((x,"radial"),(y,"restoring")):
                med = np.median(.5*(a[:2]+a[2:]),axis=-1)
                ref = np.array(g[law+"_"+component+"_m_s2"])
                delta.append(float(np.max(abs(med-ref))))
                assert delta[-1]<3.e-23
            fields[key] = np.array([x,y])*1.e11
            print(key, "force medians checked",delta[-2:],flush=True)
    np.savez_compressed("sampled.npz",s=s,z=z,phi=phi,**fields)
    Path("snapshots.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")
    output=[]
    for s0,height in ((3.49,.5),(8.45,.5)):
        k, = np.flatnonzero(s==s0)
        j = np.flatnonzero(abs(z.ravel())==height)
        r = np.sqrt(s0*s0-height*height)
        ratios=[]
        residuals=[]
        for qtag in RUNS:
            for btag in RUNS:
                xy = (fields["qumond"+qtag]-fields["newtonian"+btag])[:,j,k,:].reshape(2,-1)
                assert xy.shape==(2,128)
                values = limits(r,height,xy)
                ratios.extend(values)
                for cut in (1.,.8,.6,.4,.2,.1):
                    L = ratio_closed(cut)
                    np.testing.assert_allclose(L,ratio(cut),atol=1.e-12,rtol=0.)
                    gap = (r*xy[1]-L*height*xy[0])/(r+L*height)
                    output.append(dict(s=s0,R=r,z=height,q_ml=qtag,bar_ml=btag,minimum_q=cut,
                                       min_gap=min(gap),max_gap=max(gap),min_ratio=min(values),max_ratio=max(values)))
                    if cut==.6:
                        residuals.extend(gap)
        assert min(ratios)>1 and min(residuals)>0 and len(ratios)==512
        qlim = brentq(lambda q:ratio(q)-min(ratios),.0001,1.)
        np.testing.assert_allclose(ratio_closed(qlim),min(ratios),rtol=1.e-10)
        print(s0, height, "R", r, "minimum ratio",min(ratios),
              "maximum possible common lower q cutoff",qlim,"lower gap q>=0.6",min(residuals))
    with Path("rays.csv").open("x") as f:
        w=csv.DictWriter(f,fieldnames=list(output[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(output)


if __name__=="__main__":
    main()
