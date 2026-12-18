"""Separate aperture shifts across MUSIC geometries from shifts within one hierarchy."""
from pathlib import Path
import csv
import json
import numpy as np
from peak_mass_weights import weights
from qumond_peak_zoom_registration import cube, FIELDS
from ramses_snapshot_units import M_PER_KPC

def read(name, delimiter=","):
    with open(name) as f:
        return list(csv.DictReader(f, delimiter=delimiter))

radii={float(r["mass_msun"]):float(r["R_Mpc_h"]) for r in read("mass.csv")}
reference={(r["model"],float(r["mass_msun"]),int(r["quadrature"]),r["field"]):float(r["value"])
           for r in read("apertures.csv") if r["level"]=="13" and r["window"]=="difference"}
masses={r["name"]:float(r["baryon_msun"]) for r in read("budget.tsv", delimiter="\t") if float(r["ml"])==.5}
assert set(masses)=={"NGC2403","NGC7793","DDO154"}
masses.update({"M8":1e8,"M9":1e9,"M10":1e10})
fields=["delta","velocity_kms","compression_Myr"]
rows={}

def measure(label,root,lev):
    meta=json.loads((root/"summary.json").read_text())
    assert meta["site"]=="l_PP" and meta["original_xyz"]==[210,232,191]
    centre=(np.array(meta["original_xyz"])+meta["shift_xyz"])%256
    dx=100/2**lev
    layer=f"ics/level_{lev:03d}"
    n=int(np.ceil(2*radii[1e10]/dx))+2
    for model in "ql":
        folder=root/model/layer
        mask,h=cube(folder/"ic_refmap")
        start=(centre+.5)*2**(lev-8)-np.rint(np.array(h[4:7])/h[3])
        np.testing.assert_array_equal(start,start.astype(int))
        assert np.all(start>=n) and np.all(start+n<=mask.shape[::-1])
        cut=tuple(slice(c-n,c+n) for c in start.astype(int))
        marked=mask.T[cut].copy()==1
        del mask
        gas=np.empty((4,2*n,2*n,2*n))
        for j,key in enumerate(FIELDS):
            val,hh=cube(folder/key)
            assert hh==h
            gas[j]=val.T[cut]
            del val
        assert np.isfinite(gas).all() and gas[0].min()>-1
        rho=1+gas[0]
        # -div[(1+delta)(v-U)] = -div[(1+delta)v]+U.grad(delta).
        # Use a single bulk U within each pair of concentric windows.
        grad=np.array(np.gradient(gas[0]))
        negdiv=-sum(np.gradient(rho*gas[k+1],axis=k) for k in range(3))
        unit=365.25*86400*1e6/(h[3]*h[7]*M_PER_KPC)
        for name,mass in masses.items():
            radius=radii[1e10]*(mass/1e10)**(1/3)
            if mass in radii:
                np.testing.assert_allclose(radius,radii[mass],rtol=1e-12,atol=0)
            r=radius/dx
            side=int(np.ceil(2*r))+1
            sl=(slice(n-side,n+side),)*3
            coord=np.maximum(abs(np.arange(2*side)+.5-side)-.5,0)**2
            support=(coord[:,None,None]+coord[None,:,None]+coord[None,None,:])<(2*r)**2
            valid=marked.copy()
            for k in range(3):
                valid &= np.roll(marked,1,k)&np.roll(marked,-1,k)
            assert np.all(valid[sl][support])
            for steps in (4,8):
                a,ea=weights(r,side,steps)
                b,eb=weights(2*r,side,steps)
                assert max(abs(ea),abs(eb))<.005
                w=a-b
                np.testing.assert_allclose(w.sum(),0,atol=1e-13)
                def avg(v,window=w):
                    return np.einsum("ijk,ijk->",v[sl],window)
                u=np.array([avg(rho*v,b) for v in gas[1:]])/avg(rho,b)
                rate=(avg(negdiv)+u@np.array([avg(g) for g in grad]))*unit
                # Independent divergence with the bulk removed before differencing.
                direct=-sum(avg(np.gradient(rho*(v-u[k]),axis=k)) for k,v in enumerate(gas[1:]))*unit
                np.testing.assert_allclose(rate,direct,atol=1e-14,rtol=1e-9)
                result=np.array([avg(gas[0]),np.linalg.norm([avg(v) for v in gas[1:]]),rate])
                assert np.isfinite(result).all()
                if label=="wide13" and mass in radii:
                    for i,key in enumerate(("density","velocity")):
                        np.testing.assert_allclose(result[i],reference[model,mass,steps,key],rtol=1e-7,atol=3e-12)
                rows[label,model,name,steps]=result

measure("wide13",Path("wide"),13)
measure("compact13",Path("compact"),13)
measure("compact14",Path("compact"),14)
with open("depth.tsv","x") as f:
    writer=csv.writer(f,delimiter="\t",lineterminator="\n")
    writer.writerow("name mass_msun model field wide13 compact13 compact14 across_hierarchies within_compact max_quadrature_change".split())
    for name,mass in masses.items():
        for model in "ql":
            values=np.array([[rows[label,model,name,s] for label in ("wide13","compact13","compact14")] for s in (4,8)])
            for key,(a,b,c),err in zip(fields,values[1].T,np.max(abs(values[1]-values[0]),axis=0)):
                writer.writerow([name,mass,model,key,a,b,c,b-a,c-b,err])
