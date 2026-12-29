"""Check lagRamses forces and motion for one gas disc in three potentials."""
import csv
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from ddo154_live_qumond_seed import (read_grafic, read_live_fields, fast_poisson,
    stellar_density, fourth_order_force, discrete_phantom_density,
    UNIT_T, UNIT_L, UNIT_V, KPC_CM, BOX_KPC)
from g451_contrast import difference

N = int(os.environ.get("IV_DISC_MESH","128"))
if N not in (128,256):
    raise ValueError("Unsupported grid")
RING_WIDTH = BOX_KPC/128
DX = 1./N
A0 = 1.2e-8*UNIT_T**2/UNIT_L
R = np.arange(120,301,30)*4040*np.pi/648000.
MYR = 1.e6*365.25*86400.
FIELDS = dict(weak=.003, strong=.03, halo=0.)
X = (np.arange(N)+.5)*DX-.5
S = np.hypot(X[:,None],X[None,:])


def ring_force(f):
    t = 2*np.pi*np.arange(256)/256.
    c,s = np.cos(t),np.sin(t)
    mid = (N-1)/2.
    r = R[:,None]*N/BOX_KPC
    coords = [mid+r*c,mid+r*s,np.full((len(R),len(t)),mid)]
    radial = sum(map_coordinates(f[i],coords,order=1)*unit
                 for i,unit in enumerate((c,s)))
    return -np.median(radial,axis=1)*UNIT_L/UNIT_T**2/100.


def gravity(density, model):
    def solve(source):
        return fourth_order_force(fast_poisson(source,DX,2),DX)
    g = solve(density)
    bar = ring_force(g)
    if model=="halo":
        h = np.loadtxt("halo_density_code.dat",skiprows=1)
        halo = np.interp(np.hypot(S[:,:,None],X), *h.T, right=0.)
        return bar,solve(density+halo)
    ph = discrete_phantom_density(g,DX,A0,[0,0,FIELDS[model]*A0])
    return bar,solve(density+ph)


def measure(gas, bar, total, path):
    records = []
    for i,r in enumerate(R):
        mask = abs(S*BOX_KPC-r)<RING_WIDTH/2.
        w = gas[0][mask]
        x,y = np.where(mask)
        vx,vy = [m[mask]*UNIT_V/w for m in gas[1:3]]
        c,s = X[x,None]/S[mask,None],X[y,None]/S[mask,None]
        phi,vr = vy*c-vx*s,vx*c+vy*s
        avg = lambda z: float(np.average(z,weights=w))
        v = avg(phi)
        assert v>0
        records.append(dict(radius_kpc=r,gbar=bar[i],gravity=total[i],
                            rotation=(v*1.e3)**2/(r*KPC_CM/100.),
                            vphi_kms=v,mean_vr_kms=avg(vr),rms_vr_kms=np.sqrt(avg(vr**2)),
                            sigma_phi_kms=np.sqrt(avg((phi-v)**2)),mean_vz_kms=avg(gas[3][mask]*UNIT_V/w)))
    with open(path,"x",newline="") as f:
        table = csv.DictWriter(f,fieldnames=records[0],lineterminator="\n")
        table.writeheader()
        table.writerows(records)
    result = {}
    for name in ("gravity","rotation"):
        d = difference(R,R[:3],R[4:],bar,[a[name] for a in records])
        assert d["D_dex"] is not None
        result[name] = d
    return result


def verify(model, stage, *, initial_model=None):
    if initial_model is None:
        initial_model = model
    log = Path("run.log").read_text()
    assert all(m in log for m in ("Run completed","FFTW3 CPU direct Poisson solver enabled",
                                  "FFT direct solve DONE","HDF5 output done."))
    assert not re.search(r"ERROR:|FATAL:|Aborting|failed to converge|\bNaN\b|\bInf\b|eint_min=\s*-",log,re.I)
    assert not re.search(r"NaN_CHK.*?=\s*[1-9]",log)
    for level in range(1,int(np.log2(N))+1):
        counts = re.findall(rf"Level\s+{level} has\s+(\d+) grids",log)
        assert counts and all(int(a)==8**(level-1) for a in counts)
    steps = re.findall(r"Fine step=\s*(\d+) t=\s*([.E+0-9-]+) dt=\s*([.E+0-9-]+)",log)
    assert steps and all(np.isfinite(float(c)) and float(c)>0 for _,_,c in steps)
    assert ("full QUMOND with phantom density" in log)==(model!="halo")
    if model!="halo":
        ext = re.search(r"g_ext = \(([^)]+)\)",log)
        np.testing.assert_allclose(np.fromstring(ext[1],sep=" "),[0.,0.,FIELDS[initial_model]*1.2e-8],rtol=1.e-10)
    seed = json.loads(Path("seed.json").read_text())
    assert seed["mesh"]==N and seed["box_kpc"]==BOX_KPC
    ic = [read_grafic(Path("ic/ic_"+name),N) for name in "duvwp"]
    assert np.isfinite(ic).all() and ic[0].min()>0 and ic[4].min()>0
    initial = [ic[0],*(ic[0]*v for v in ic[1:4])]
    star = stellar_density(N,seed)
    bi,fi = gravity(ic[0]+star,initial_model)
    start = measure(initial,bi,ring_force(fi),"initial.csv")
    del initial,ic
    snap = Path("output_00001/data_00001.h5")
    gas,actual,_,time,step = read_live_fields(snap,model)
    dt = time*UNIT_T/MYR
    assert int(steps[-1][0])>=step
    assert gas.shape==(5,N,N,N) and gas[0].min()>0
    e = gas[4]-.5*np.sum(gas[1:4]**2,axis=0)/gas[0]
    assert np.isfinite(e).all() and e.min()>0
    masserr = float(gas[0].mean()/seed["input_mass_code"]-1.)
    assert abs(masserr)<1.e-8
    bar,ref = gravity(gas[0]+star,model)
    def error(f):
        return float(np.sqrt(np.sum((actual-f)**2)/np.sum(f**2)))
    err0,err1 = error(fi),error(ref)
    print(model,stage,step,dt,err0,err1,masserr,flush=True)
    if stage=="first":
        assert step==1 and 0.<dt<.5 and err0<1.e-7
    else:
        assert stage=="20myr" and 20.<=dt<20.5 and step>1 and err1<.002
    # Forces in the dump precede its last hydro update. Use the
    # recomputed field of the saved density in both terms of D.
    end = measure(gas,bar,ring_force(ref),"final.csv")
    report = dict(mesh=N,ring_width_kpc=RING_WIDTH,model=model,stage=stage,external_a0=FIELDS[model],step=step,
                  time_myr=dt,relative_mass_error=masserr,initial_L2=err0,saved_L2=err1,
                  min_density=gas[0].min(),min_internal_energy=e.min(),
                  min_pressure_over_density=(2./3.*e/gas[0]).min(),
                  max_pressure_over_density=(2./3.*e/gas[0]).max(),
                  snapshot_bytes=snap.stat().st_size,initial=start,final=end)
    Path("report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


def compare():
    rows = {m:json.loads(Path(m,"report.json").read_text()) for m in FIELDS}
    assert len({a["stage"] for a in rows.values()})==1
    for m in FIELDS:
        assert rows[m]["model"]==m
        for k in ("inner_dex","outer_dex","D_dex"):
            assert rows[m]["initial"]["rotation"][k]==rows["weak"]["initial"]["rotation"][k]
    delta = {epoch:{k:rows["strong"][epoch][k]["D_dex"]-rows["weak"][epoch][k]["D_dex"]
                    for k in ("rotation","gravity")} for epoch in ("initial","final")}
    delta["range_time_myr"] = [min(a["time_myr"] for a in rows.values()),
                                max(a["time_myr"] for a in rows.values())]
    Path("delta.json").write_text(json.dumps(delta,indent=2,allow_nan=False)+"\n")
    print(delta)


if __name__=="__main__":
    if sys.argv[1]=="compare":
        compare()
    else:
        verify(*sys.argv[1:])
