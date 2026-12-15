"""Separate field discretization from angular quadrature in DDO 52 ring medians."""
from pathlib import Path
import csv
import numpy as np
from ddo52_force_resolution import source_inputs,mass_map
from ddo52_fixed_field import (A0_CGS,UNITS_TIME_S,density_reference,discrete_reference,
                              disc_plane_force_components,contrast)
from qumond_remap_fft import uniform

meta,src,light,_,r,idx=source_inputs()
radius=r[idx]
a0=A0_CGS*UNITS_TIME_S**2/src["unit_length_cm"]
with open("controls.csv") as f:
    base={(int(s["n"]),s["map"]):s for s in csv.DictReader(f) if s["method"]=="full"}
with open("reference.csv") as f:
    alt={(int(s["n"]),s["map"]):s for s in csv.DictReader(f)}

def evaluate(rho,method):
    n=len(rho)
    if method=="face":
        fields=uniform(rho,4*np.pi,a0)
    else:
        fields=discrete_reference(rho,1/n,a0)
    values=[]
    for v in fields:
        # Only x and y components are needed for inward radial projection.
        if method=="face":
            class Components:
                shape=(3,n,n,n)
                def __getitem__(self,i):
                    return v[i]
            force=Components()
        else:
            force=v
        x=disc_plane_force_components(force,radius,src,nphi=4096)[0]
        values.append((-x if method=="face" else x)/a0)
    return np.stack(values)

def measure(pair):
    b,q=np.median(pair,axis=-1)
    if np.min([b,q])<=0 or not np.isfinite([b,q]).all():
        raise ValueError("Invalid median")
    e=b/(-np.expm1(-np.sqrt(b)))
    B,Q,E=[contrast(radius,x) for x in (b,q,e)]
    return B,Q,E,Q-E

with open("angles.csv","x") as f:
    writer=csv.writer(f,lineterminator="\n")
    writer.writerow("mesh map method nphi phase baryons qumond empirical Q_E".split())
    for n in (128,256,512):
        for k in ("natural","robust"):
            path,ms,mg=mass_map(meta,k)
            rho=density_reference(path,src,n,[ms,mg])
            results={}
            for method,original,ref in (("face",128,base),("cell",64,alt)):
                values=evaluate(rho,method)
                for count in (64,128,256,512,1024,2048,4096):
                    step=4096//count
                    for phase in range(step):
                        row=measure(values[:,:,phase::step])
                        if count==original and phase==0:
                            np.testing.assert_allclose(row,[float(ref[n,k][j]) for j in
                                ("baryons","qumond","empirical","Q_E")],atol=1e-12,rtol=0)
                        writer.writerow([n,k,method,count,phase,*row])
                        results[method,count,phase]=row[-1]
            del rho
            dense=results["cell",4096,0]-results["face",4096,0]
            old=results["cell",64,0]-results["face",128,0]
            print(n,k,"original",old,"matched4096",dense,"angular",old-dense,flush=True)
            for method,count in (("face",128),("cell",64)):
                print(method,"dense",results[method,4096,0],"phase range",
                      np.ptp([results[method,count,i] for i in range(4096//count)]),
                      "2048 shift",results[method,4096,0]-results[method,2048,0],flush=True)
