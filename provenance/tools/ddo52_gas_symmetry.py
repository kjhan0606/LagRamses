"""Hold every gas shell fixed while filtering azimuthal modes before both solves."""
import csv
import gzip
from pathlib import Path
import numpy as np
from ddo52_force_resolution import source_inputs, mass_map, radial_fields
from ddo52_fixed_field import contrast, halo_predictions, PRIMARY

meta,source,light,angles,radii,primary=source_inputs()
stellar=light["mass_Msun_ML05"]["measured_inner_plus_outer_exponential"]
with open("reference.csv") as f:
    ref={(int(r["n"]),r["map"]):r for r in csv.DictReader(f)}
with open("resolution_rings.csv") as f:
    rings={(int(r["mesh"]),r["weighting"],r["model"],float(r["angle_arcsec"])):float(r["g_m_s2"])
           for r in csv.DictReader(f)}

def transform(path,key,order):
    with gzip.open(path,"rt") as f:
        header=next(f)+next(f)
        size=int(header.splitlines()[1].split()[0])
        a=np.loadtxt(f).reshape(size,size,2)
    coord=2*np.arange(size)+1-size
    shell=np.unique(coord[:,None]**2+coord[None,:]**2,return_inverse=True)[1].ravel()
    gas=a[:,:,1]
    avg=sum(np.rot90(gas,i) for i in range(0,4,4//order))/order
    np.testing.assert_allclose(avg,np.rot90(avg,4//order),rtol=1e-13,atol=1e-15)
    def sums(x):
        return np.bincount(shell,weights=x.ravel())
    err=np.sum(abs(sums(gas)-sums(avg)))/np.sum(abs(gas))
    if not err<1e-13:
        raise ArithmeticError(err)
    out=Path(f"{key}_{order}.dat")
    a[:,:,1]=avg
    with out.open("x") as f:
        f.write(header)
        np.savetxt(f,a.reshape(-1,2),fmt="%.17e")
    return out,err

def bend(g):
    c=contrast(radii[primary],g[primary])
    if c is None or not np.isfinite(c):
        raise ValueError("Invalid bend")
    return c

with open("symmetry.csv","x") as table,open("rings.csv","x") as profile:
    w=csv.writer(table,lineterminator="\n")
    p=csv.writer(profile,lineterminator="\n")
    w.writerow("n map order shell_error baryon Q E Q_E delta_Q_E Q_NFW Q_DC14".split())
    p.writerow("n map order arcsec baryon_si qumond_si".split())
    for key in ("natural","robust"):
        path,ms,mg=mass_map(meta,key)
        maps={1:(path,0.),**{i:transform(path,key,i) for i in (2,4)}}
        for n in (256,512):
            for order,(file,err) in maps.items():
                fields=radial_fields(file,source,n,radii,ms,mg)
                b,q=fields["newtonian"],fields["qumond"]
                for a,x,y in zip(angles,b,q,strict=True):
                    p.writerow([n,key,order,a,x,y])
                if min(b[primary])<=0:
                    raise ValueError("Nonpositive baryonic force")
                bp=b[primary]
                emp=contrast(radii[primary],bp/(-np.expm1(-np.sqrt(bp/1.2e-10))))
                Q=bend(q)
                if order==1:
                    baseline=Q-emp
                    for model,g in fields.items():
                        np.testing.assert_allclose(g,[rings[n,key,model,a] for a in angles],rtol=1e-10,atol=1e-23)
                    np.testing.assert_allclose(baseline,float(ref[n,key]["Q_E"]),atol=1e-12,rtol=0)
                _,haloes,_=halo_predictions(radii,primary,stellar,b,key)
                nominal,=[h for h in haloes if h["stellar_offset_dex"]==h["concentration_offset_dex"]==0]
                row=[n,key,order,err,bend(b),Q,emp,Q-emp,Q-emp-baseline,
                     Q-nominal["primary_contrast_dex"],Q-nominal["dc14_primary_contrast_dex"]]
                w.writerow(row)
                print(*row,flush=True)
