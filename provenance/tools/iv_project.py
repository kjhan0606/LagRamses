"""Projection of the signed DDO 154 dipole onto a complete line-of-sight velocity ring."""
import csv
import json
from pathlib import Path
import sys
import numpy as np

from disc_linear_response import MYR
from peak_ddo154_los import r, check, projected
from peak_ddo154_trace import trace, acceleration, rotation
from iv_harmonics import A0

ALPHA = np.arange(180)*np.pi/180.
SELECT = slice(1,-1)  # trajectories can use extrapolated speeds near the grid endpoints


def split(u, v):
    theta = np.arange(u.shape[1])*2*np.pi/u.shape[1]
    c,s = np.cos(theta), np.sin(theta)
    x,y = u*c-v*s,u*s+v*c
    z = np.exp(2j*theta)
    h = ((x-1j*y)*z).mean(1)
    j = ((x+1j*y)*z).mean(1)
    # Fit a projected velocity map, including a systemic velocity and
    # the circular and radial first harmonics independently on every ring.
    design = np.column_stack((np.ones(len(theta)),c,s,z.real,z.imag))
    operator = np.linalg.pinv(design)
    fit_x,fit_y = operator@x.T,operator@y.T
    def coeff(fit):
        return fit[3]+1j*fit[4]
    los = np.cos(ALPHA[:,None])*coeff(fit_y)-np.sin(ALPHA[:,None])*coeff(fit_x)
    inferred = -1j*np.exp(-1j*ALPHA[:,None])*los
    check(inferred,h[None,:]-np.exp(-2j*ALPHA[:,None])*j[None,:],atol=1.e-12,rtol=1.e-11)
    check(inferred.mean(0),h,atol=1.e-12,rtol=1.e-11)
    return h,j,inferred


def verify():
    theta = np.arange(128)*np.pi/64
    # u + i v is in the rotating ring basis. The Cartesian vector has
    # one extra positive phase factor, shifting +1 and -3 to +2 and -2.
    z = 2*np.exp(1j*theta)+.7*np.exp(-3j*theta)+4*np.exp(2j*theta)
    for offset in [0.,3.-17j]:
        f = z+offset*np.exp(-1j*theta)+22j
        a,b,_ = split(f.real[None],f.imag[None])
        check(a,2.,atol=1.e-13)
        check(b,.7,atol=1.e-13)


def for_model(path,model,t,n,angles,reference,rows):
    index = ("newton","qumond").index(model)
    forces = [acceleration(path,name,index) for name in ("disc_one","disc_pair")]
    full,paired = [trace(a,t,n,angles,1.)[0] for a in forces]
    # One minus pair. The pair has no m=2 velocity in this setup.
    diff = full-paired
    if t in (50,100) and n==64:
        prior = reference["cases"][model][str(t)]["fine"]["third"]
        spec = np.fft.rfft(-diff,axis=1,norm="forward")
        current = projected(spec,3)
        for key in ("minimum","maximum"):
            check(current[key],prior[key],rtol=1.e-10,atol=1.e-12)
    h,j,signal = split(diff[...,0],diff[...,1])
    hfull,jfull,_ = split(full[...,0],full[...,1]+rotation(r)[:,None])
    check(h,hfull,atol=1.e-7,rtol=0)
    check(j,jfull,atol=1.e-7,rtol=0)
    ref = np.loadtxt("signed.csv",delimiter=",",skiprows=1)
    check(r,ref[:,0],atol=1.e-12)
    initial = -ref[:,index+1]*A0*MYR/1000.
    if t==.01:
        check(h.real/t,initial,atol=1.e-7,rtol=2.e-3)
    # The component of the fitted m=2 coefficient in phase with the
    # negative gradient is -Re(inferred). Its sign can differ from H.
    v = -signal.real
    if rows is not None:
        for i,radius in enumerate(r):
            rows.append(dict(model=model,time_myr=t,radius_kpc=radius,
                gradient_impulse_kms=-initial[i]*t,along_kms=-h[i].real,
                cross_kms=-h[i].imag,leakage_kms=abs(j[i]),
                third_real_kms=j[i].real,third_imag_kms=j[i].imag,
                minimum_kms=-h[i].real-abs(j[i]),maximum_kms=-h[i].real+abs(j[i]),
                positive_views=int(sum(v[:,i]>0))))
    return h,j,signal


def main(path):
    verify()
    with open("offset.csv") as f:
        old = [a for a in csv.DictReader(f) if a["parent"]==path.name]
    assert len(old)==len(r)
    cols = ("r_kpc","newton_a0","qumond_a0")
    np.savetxt("signed.csv",[[float(a[k]) for k in cols] for a in old],delimiter=",",
               header=",".join(cols),comments="")
    reference = json.loads(Path("trajectories.json").read_text())
    rows,report,views = [],{},[]
    for t in (.01,10,20,50,100):
        signals = {}
        for model in ("newton","qumond"):
            print(t,model,flush=True)
            fine = for_model(path,model,t,64,128,reference,rows)
            coarse = for_model(path,model,t,32,64,reference,None)
            signals[model] = fine
            h,j,signal = fine
            report[f"{model}_{t}"] = dict(
                max_sampling_change_kms=float(np.max(abs(coarse[-1]-signal))),
                mean_along_kms=-h[SELECT].real.mean(),
                mean_cross_kms=-h[SELECT].imag.mean(),
                outer3_along_kms=-h[-4:-1].real.mean(),
                outer3_leakage_kms=abs(j[-4:-1].mean()),
                max_leakage_kms=np.max(abs(j[SELECT])))
        h,j,signal = [a-b for a,b in zip(signals["qumond"],signals["newton"])]
        stats = {}
        for name,sl in (("interior",SELECT),("outer3",slice(-4,-1)),("inner3",slice(1,4))):
            v = -signal[:,sl].real.mean(1)
            centre,amp = -h[sl].real.mean(),abs(j[sl].mean())
            check(v.mean(),centre,atol=1.e-12)
            check(np.sqrt(2)*v.std(),amp,atol=1.e-12)
            frac = np.arccos(np.clip(-centre/amp,-1.,1.))/np.pi if amp else float(centre>0)
            stats[name] = dict(uniform_mean_kms=centre,minimum_kms=centre-amp,
                               maximum_kms=centre+amp,fraction_positive=frac,
                               rms_leakage_kms=v.std())
            for k,a in enumerate(ALPHA):
                views.append(dict(time_myr=t,radial_range=name,angle_deg=k,
                                  delta_kms=v[k]))
        report[f"contrast_{t}"]=stats
    for name,values in (("rings.csv",rows),("views.csv",views)):
        with open(name,"x",newline="") as f:
            table=csv.DictWriter(f,fieldnames=values[0],lineterminator="\n")
            table.writeheader()
            table.writerows(values)
    Path("result.json").write_text(json.dumps(report,allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    main(Path(sys.argv[1]))
