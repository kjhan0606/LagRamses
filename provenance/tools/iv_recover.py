"""Project DDO 154 hydro fields, then compare label-free estimates to the simulation."""
import csv
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d

from iv_spectrum import PITCH, NPIX, DV, CHANNEL, R, ANGLES, BEAMS, check, recover
from ddo154_live_qumond_seed import block_mean, read_grafic, read_live_fields, UNIT_V, KPC_CM
from g451_contrast import difference


def spectra(rho,vy,vz,inc):
    # Sky major axis is parallel to x. Deposit along projected y and
    # line-of-sight velocity by linear interpolation, preserving the centroid.
    a = np.radians(inc)
    n = rho.shape[0]
    assert n==128 and rho.shape==(n,n,n) and rho.min()>0
    y = np.arange(n)+.5-n/2.
    pos = y[:,None]*np.cos(a)-y[None,:]*np.sin(a)+NPIX/2-.5
    lo = np.floor(pos).astype(int)
    assert lo.min()>=0 and lo.max()<NPIX-1
    dy = pos-lo
    v = vy*np.sin(a)+vz*np.cos(a)
    # Only very tenuous material may fall outside the padded velocity window.
    limit = CHANNEL.max()-40.
    good = abs(v)<=limit
    lost = rho[~good].sum()/rho.sum()
    assert lost<1.e-4
    v = np.where(good,v,0.)
    mass = rho*good
    u = (v-CHANNEL[0])/DV
    iv = np.floor(u).astype(int)
    du = u-iv
    cube = np.zeros((NPIX,NPIX,len(CHANNEL)))
    for i in range(n):
        row = cube[(NPIX-n)//2+i]
        k = lo*len(CHANNEL)+iv[i]
        for j,w in ((0,1.-dy),(len(CHANNEL),dy)):
            for l,f in ((0,1.-du[i]),(1,du[i])):
                row += np.bincount((k+j+l).ravel(),(mass[i]*w*f).ravel(),
                                   minlength=row.size).reshape(row.shape)
    cube = gaussian_filter1d(cube,8.12/DV,axis=2,mode="constant")
    np.testing.assert_allclose(cube.sum(),mass.sum(),rtol=1.e-11,atol=0)
    np.testing.assert_allclose(cube@CHANNEL@np.ones(NPIX),
                               np.pad((v*mass).sum((1,2)),(NPIX-n)//2),rtol=1.e-10,atol=1.e-10)
    return cube,lost


def tabulate(name,rows):
    with open(name,"x",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def observe(mode,tag):
    if mode=="injection":
        rho = read_grafic(Path("ic/ic_d"),128)
        vy = read_grafic(Path("ic/ic_v"),128)*UNIT_V
        vz = read_grafic(Path("ic/ic_w"),128)*UNIT_V
        if tag=="raised":
            x = (np.arange(128)-63.5)*PITCH
            outer = np.hypot(x[:,None],x[None,:])>=R[3]
            vy[outer] *= 1.1
    else:
        u,_,_,_,_ = read_live_fields(Path(tag,"output_00001/data_00001.h5"),"hydro")
        assert u.shape[1]==int(os.environ.get("IV_DISC_MESH","128"))
        if u.shape[1]==256:
            # Preserve mass and all three momenta on the same emission grid.
            u = np.array([block_mean(a,2) for a in u[:4]])
        rho = u[0]
        vy,vz = [v*UNIT_V/rho for v in u[2:4]]
    fits = {}
    for inc in ANGLES:
        cube,lost = spectra(rho,vy,vz,inc)
        for beam,rows in recover(cube,inc).items():
            fits[inc,beam] = (rows,lost)
    return fits


def run(mode):
    check()
    assert mode in ("injection","live")
    test = mode=="injection"
    tags = ("base","raised") if test else ("weak","strong","halo")
    # No gravity, model names, reference velocities or D enter the fit.
    fits = {tag:observe(mode,tag) for tag in tags}
    values,all_rows,contrasts = {},[],[]
    for tag in tags:
        parent = "weak" if test else tag
        with open(parent+("/initial.csv" if test else "/final.csv")) as f:
            truth = list(csv.DictReader(f))
        np.testing.assert_allclose([float(t["radius_kpc"]) for t in truth],R,rtol=1.e-13)
        bar = [float(t["gbar"]) for t in truth]
        v = np.array([float(t["vphi_kms"]) for t in truth])
        if tag=="raised":
            v[R>R[3]] *= 1.1
        def D(speed):
            assert np.all(speed>0)
            acc = (speed*1000.)**2/(R*KPC_CM/100.)
            return difference(R,R[:3],R[4:],bar,acc)["D_dex"]
        for (inc,beam),(rows,lost) in fits[tag].items():
            speed = np.array([row["vphi"] for row in rows])
            values[tag,inc,beam] = (D(v),D(speed))
            for j,row in enumerate(rows):
                all_rows.append(dict(case=tag,inclination=inc,fwhm_kpc=beam,
                                     lost_fraction=lost,**row))
    for inc in ANGLES:
        for beam in BEAMS:
            a,b = [values[tag,inc,beam] for tag in tags[:2]]
            x,y = b[0]-a[0],b[1]-a[1]
            if test:
                np.testing.assert_allclose(x,2.*math.log10(1.1),atol=1.e-12,rtol=0)
            else:
                np.testing.assert_allclose(x,json.loads(Path("delta.json").read_text())["final"]["rotation"],
                                           atol=1.e-12,rtol=0)
            contrasts.append(dict(inclination=inc,fwhm_kpc=beam,truth_dex=x,fit_dex=y,
                                  bias_dex=y-x,**{tag+"_D_dex":values[tag,inc,beam][1] for tag in tags}))
    tabulate("spectra_rings.csv",all_rows)
    tabulate("recovery.csv",contrasts)


if __name__=="__main__":
    run(sys.argv[1])
