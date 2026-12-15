"""Vertical force at two fixed positions selected in Grammar 1761004.

Vary the exponential gas scale height. Keep the input radial profiles and
the stellar scale height fixed. No new sample or measured velocity enters.
"""
from pathlib import Path
from itertools import product
import csv
import json
import os

import numpy as np
from scipy.ndimage import map_coordinates

from ngc2403_fr02_periodic_boxes import KPC_CM, solve_disc


HEIGHTS = (0.10,0.20,0.40,0.80)
GRIDS = ((64,.125),(128,.125),(64,.0625))
ML = (.50,.70)
S = np.array([9.94,8.94])
Z = np.array([.50,1.00])
R = np.sqrt(S**2-Z**2)
ANGLE = 2*np.pi*np.arange(64)/64


def restoring(phi,width,length,time):
    # Fold (x,y) onto the first quadrant, then evaluate four displaced
    # potentials with linear interpolation. The z stencil stays above zero.
    pos = np.array([np.abs(np.outer(R,np.cos(ANGLE))),
                    np.abs(np.outer(R,np.sin(ANGLE))),
                    np.broadcast_to(Z[:,None],(2,64))])/width-.5
    assert np.max(pos)<len(phi)-2 and np.min(pos[2])>2.
    def evaluate(step):
        p = pos.copy()
        p[2]+=step
        return map_coordinates(phi,p,order=1,mode="reflect",prefilter=False)
    d = 8*(evaluate(1)-evaluate(-1))-(evaluate(2)-evaluate(-2))
    return d/(12*width/64.)*length/(100*time**2)*1.e11


def save(file,rows):
    with Path(file).open("x") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    if not __debug__:
        raise ValueError("Checks require assertions")
    root=Path(__file__).resolve().parents[1]/"results"
    d=root/"rar_ngc2403_fr02_recovery_20261108/gate512"
    rays=root/"rar_direction_1760527/rays"
    meta=json.loads((rays/"snapshots.json").read_text())
    c=json.loads((d/"source_contract.json").read_text())
    stars,gas=(np.loadtxt(d/p,skiprows=1) for p in ("star_profile_code.dat","hi_profile_code.dat"))
    length=c["unit_length_cm"]
    time=meta["newtonian05"]["unit_time_s"]
    assert all(v["unit_time_s"]==time for v in meta.values())
    assert abs(length/KPC_CM-64)<1.e-12
    assert c["gas_scaleheight_kpc"]==.2 and c["gas_exp_scaleheight_code"]==.2/64
    assert .241<c["star_exp_scaleheight_code"]*64<.242
    with np.load(rays/"sampled.npz") as data:
        pairs=np.array([np.flatnonzero(data["s"]==s).item() for s in S])
        np.testing.assert_allclose(ANGLE,data["phi"],rtol=0.,atol=1.e-14)
        ref={k:np.stack([data[k][1,j,pairs[j],:] for j in range(2)]) for k in meta}
    print("Fixed P and Q",R,Z,"qstar",np.sqrt((Z[1]**2-Z[0]**2)/(R[0]**2-R[1]**2)),flush=True)
    rows,profiles,discrepancies=[],[],[]
    grav={}
    for box,width in GRIDS:
        rays_at={}
        for h,ml in product(HEIGHTS,ML):
            contract=dict(c,gas_scaleheight_kpc=h,gas_exp_scaleheight_code=h/64)
            samples=[]
            def capture(phi,vb):
                samples.append(restoring(phi,width,length,time))
            masses,vb,vq=solve_disc(stars,gas,contract,ml,round(box/(2*width)),S,time,
                                    int(os.environ.get("SLURM_CPUS_PER_TASK","4")),
                                    dx=width/64.,sample_field=capture)
            np.testing.assert_allclose(masses,grav.setdefault((width,ml),masses),rtol=3.e-12,atol=0.)
            a=np.array(samples)
            assert a.shape==(2,2,64) and np.all(a>0.)
            rays_at[h,ml]=a
            if box==64 and width==.125 and h==.20:
                for v,law in zip(a,("newtonian","qumond"),strict=True):
                    diff=np.max(abs(v-ref[law+f"{round(ml*10):02d}"]))
                    assert diff<2e-9,diff
                    discrepancies.append(float(diff))
            profiles.append(dict(box=box,cell_kpc=width,h=h,ml=ml,masses=masses,
                                 newtonian=a[0].tolist(),qumond=a[1].tolist()))
            print("Solved",box,width,h,ml,flush=True)
        for (hq,mq),(hb,mb) in product(rays_at,repeat=2):
            p,q=rays_at[hq,mq][1]-rays_at[hb,mb][0]
            assert min(p)>0 and min(q)>0
            delta=p-.5*q
            rows.append(dict(box=box,cell_kpc=width,hq=hq,hb=hb,mq=mq,mb=mb,
                             min_YP=min(p),min_YQ=min(q),min_margin=min(delta),
                             min_error=max(0.,min(delta)/1.5),min_fraction=max(0.,min(delta/p)),
                             max_margin=max(delta),i_error=int(np.argmin(delta)),i_fraction=int(np.argmin(delta/p))))
    assert len(discrepancies)==4 and len(rows)==192 and len(profiles)==24
    print("Compiled 125 pc absolute discrepancies",discrepancies)
    save("bounds.csv",rows)
    Path("profiles.json").write_text(json.dumps(profiles,allow_nan=False)+"\n")
    print("QUMOND and Newtonian gas heights, smallest signed margin, error, fraction")
    for hq,hb in product(HEIGHTS,repeat=2):
        group=[r for r in rows if r["hq"]==hq and r["hb"]==hb]
        assert len(group)==12
        print(hq,hb,*[min(r[k] for r in group) for k in ("min_margin","min_error","min_fraction")])
    for key,group in [("matched gas heights and stellar masses", [r for r in rows if r['hq']==r['hb'] and r['mq']==r['mb']]),
                      ("common gas height",[r for r in rows if r['hq']==r['hb']]),("free",rows)]:
        print(key,"smallest signed gap",min(group,key=lambda r:r["min_margin"]))


if __name__=="__main__":
    main()
