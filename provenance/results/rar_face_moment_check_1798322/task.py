"""Recover radial gravity using signed AMR fluxes and changes of the gas momentum."""
import csv
import json
from pathlib import Path

import numpy as np


def check(a, b, scale=1.e-15):
    np.testing.assert_allclose(a, b, atol=scale, rtol=2.e-10)


def rms(v):
    return float(np.sqrt(np.mean(v**2)))


def records(d, key, n):
    data = np.loadtxt(d/key, usecols=range(1,n+1))
    assert np.isfinite(data).all()
    return data


def projection(d, step, epoch, cfg, target):
    """Independent post-flux momentum before either gravity kick in the archived run."""
    dots = np.zeros((6,3))
    for rank in range(1,5):
        tag = f"rank{rank:05d}"
        data = np.loadtxt(d/f"gravity_kicks_{step:05d}_{tag}.tsv", ndmin=2)
        field = np.loadtxt(d/f"composite_epoch_{epoch:05d}_{tag}_leaf.tsv", ndmin=2)
        pre = data[data[:,0]==0]
        pre = pre[np.argsort(pre[:,1])]
        field = field[np.argsort(field[:,0])]
        np.testing.assert_array_equal(field[:,:2],pre[:,1:3])
        assert np.unique(field[:,0]).size==len(field)
        check(pre[:,6:9], field[:,10:13])
        x = field[:,2:5]-cfg[1:4]-(target-cfg[0])*cfg[4:7]
        x -= np.rint(x)
        z = x@cfg[7:10]
        x -= z[:,None]*cfg[7:10]
        r = np.linalg.norm(x,axis=1)
        W = np.maximum(1-((r[:,None]-cfg[12:])/cfg[10])**2,0.)**3
        W *= (np.maximum(1-(z/cfg[11])**2,0.)**3*field[:,5]**3)[:,None]
        p = pre[:,9:12] - pre[:,4:5]*cfg[4:7]
        dots[:,0] += W.T@np.sum(x*p,axis=1)
        dots[:,1] -= W.T@(pre[:,3]*np.sum(x*pre[:,6:9],axis=1))
        dots[:,2] += W.T@pre[:,4]
    return dots.T


summary = {}
rows = []
series = {}
for model in ("qumond","newton"):
    d = Path("compact")/model
    archive = Path("archive")/model
    cfg = np.loadtxt(d/"rar_windows.in")
    np.testing.assert_array_equal(np.loadtxt(archive/"rar_windows.in"),cfg)
    win = records(d,"windows.txt",19)
    old = records(archive,"windows.txt",19)
    assert win.shape==old.shape==(192,19)
    check(win,old)
    state = {(int(a[0,0]),int(a[0,1])):a for a in win.reshape(-1,6,19)}
    terms = records(d,"moments.txt",10).reshape(8,6,10)
    same = np.array_equal(win,old)
    diff = []
    epoch = 0
    for i,face in enumerate(terms):
        begin,end = state[i,0],state[i,1]
        np.testing.assert_array_equal(face[:,:2],begin[:,[0,2]])
        check(face[:,2],end[:,3])
        check(face[:,3],end[:,3]-begin[:,3])
        mass = (begin[:,6]+end[:,6])/2
        factor = mass*face[:,3]
        p0,g0,pnative,mbulk,pcoarse,mcoarse = face[:,4:].T
        impulse = pnative+mbulk+pcoarse+mcoarse
        p_after,g_start,m_after = projection(archive,i,epoch,cfg,face[0,2])
        epoch += 2+int((i,2) in state)
        diff.append(np.abs([p0+impulse-p_after, g0-g_start,m_after-end[:,6]]))
        # This estimate reads no force column. All three momentum terms
        # are projected at the same spatial locations at the end of the step.
        estimate = (p0 + impulse - end[:,11])/factor
        direct = (g0 + end[:,12])/(2*mass)
        moving = (begin[:,12]+end[:,12])/(2*mass)
        translation = (p0-begin[:,11])/factor
        time = (begin[:,11]-end[:,11])/factor
        fluid = (begin[:,[10,13,14,15]]+end[:,[10,13,14,15]]).sum(axis=1)/(2*mass)
        check(estimate,time+translation+impulse/factor)
        coarse = (pcoarse+mcoarse)/factor
        bulk = (mbulk+mcoarse)/factor
        for j in range(6):
            rows.append(dict(model=model,step=i,ring=j+1,r=begin[j,5],direct=direct[j],estimated=estimate[j],
                             error=estimate[j]-direct[j],continuum=fluid[j]+time[j]-moving[j],
                             transport=impulse[j]/factor[j],translation=translation[j],time=time[j],
                             coarse=coarse[j],bulk=bulk[j],weight_change=direct[j]-moving[j],
                             fluid=fluid[j],native_momentum=pnative[j]/factor[j],native_mass=mbulk[j]/factor[j],
                             coarse_momentum=pcoarse[j]/factor[j],coarse_mass=mcoarse[j]/factor[j]))
    # The first publication is epoch zero. Count it alongside the 23 updates.
    assert epoch+1==len(list(archive.glob("composite_epoch_*_rank00001_leaf.tsv")))==24
    measures = {k:np.array([row[k] for row in rows if row["model"]==model]) for k in rows[0] if k!="model"}
    series[model] = measures
    summary[model] = dict(identical_windows=same, max_archived_difference=np.max(diff,axis=(0,2)).tolist())
series["difference"] = {key:v-series["newton"][key] for key,v in series["qumond"].items()}
summary["difference"] = {}
for model, a in series.items():
    scale = rms(a["direct"])
    error = a["error"]
    correction = a["transport"]+a["translation"]-a["fluid"]-a["weight_change"]
    check(a["continuum"]+correction,error)
    summary[model].update(
        rms_direct=scale, rms_error=rms(error), relative_error=rms(error)/scale,
        max_abs_error=float(max(abs(error))),
        relative_no_coarse=rms(error-a["coarse"])/scale,
        relative_no_bulk=rms(error-a["bulk"])/scale,
        relative_no_translation=rms(error-a["translation"])/scale,
        relative_no_weight_change=rms(error+a["weight_change"])/scale,
        rms_continuum=rms(a["continuum"]),rms_flux_correction=rms(correction),
        correct_sign=int(sum(a["direct"]*a["estimated"]>0)))
with open("budget.csv","x",newline="") as f:
    writer = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
Path("report.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print(json.dumps(summary),flush=True)
for model in ("newton","qumond"):
    assert max(summary[model]["max_archived_difference"])<1.e-14
for s in summary.values():
    assert s["relative_error"]<1.e-8 and s["correct_sign"]==48
print("FACE_MOMENT_VERIFIED")
