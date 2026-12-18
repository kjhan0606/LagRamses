"""Geometric and gas-mass requirements for an axis-aligned NGC 2403 analogue at z=0."""
import csv
import json
import math
from pathlib import Path
import numpy as np

c=json.loads(Path("source_contract.json").read_text())
m=json.loads(Path("mass.json").read_text())["q"]["mean_baryon_mass_msun"]["14"]
gas=np.loadtxt("hi_profile_code.dat",skiprows=1)
r=np.loadtxt("compiled.csv",skiprows=1,delimiter=",",usecols=0)
assert len(r)==64 and max(r)<c["gas_taper_start_kpc"]
sigma=np.interp(r/64,*gas.T)/c["surface_density_factor_per_msun_pc2"]
height=c["gas_scaleheight_kpc"]*1000
assert height==200 and np.all(sigma>0)
# Independent check that the archived gas profile includes the helium correction.
grid=np.linspace(0,c["gas_taper_end_kpc"],100001)
s=np.interp(grid/64,*gas.T)/c["surface_density_factor_per_msun_pc2"]
s*=np.clip((grid[-1]-grid)/(grid[-1]-c["gas_taper_start_kpc"]),0,1)
mass=2*np.pi*1e6*np.sum((grid*s)[1:])*grid[1]
assert math.isclose(mass,c["gas_total_mass_msun_with_taper"],rel_tol=1e-5)
def width(level):
    return 1.e8/.6736/2**level

def octs(level,radius,z):
    # Grid origin at the galactic centre. Count parent cubes with nonzero intersection.
    side=width(level-1)
    q=radius/side
    i=np.arange(math.ceil(q))
    area=int(np.ceil(np.sqrt(q*q-i*i)).sum())
    return 8*area*math.ceil(z/side)
assert octs(21,width(20),width(20))==8
assert octs(21,2*width(20),width(20))==32
initial=47607589
result=[]
with open("gas.csv","x") as f:
    w=csv.writer(f)
    w.writerow(["level","radius_kpc","gas_msun_pc2","parent_gas_msun","max_m_refine"])
    for level in (19,20,21,22):
        dx=width(level-1)
        # Parent cell abuts the midplane. Treat the local surface density as radially constant.
        cell=sigma*dx**2*(-np.expm1(-dx/height))/2
        for radius,density,mc in zip(r,sigma,cell):
            w.writerow([level,radius,density,mc,mc/m])
        counts=[]
        for radius in (3000,10000,21000):
            for z in (400,1000):
                by_level=[octs(i,radius,z) for i in range(15,level+1)]
                added=sum(by_level)
                leaves=initial+7*added
                counts.append(dict(radius_pc=radius,halfheight_pc=z,extra_octs=added,
                    extra_leaves=7*added,total_leaves=leaves,
                    added_gmres_gib=7*added*45*8/2**30,
                    total_gmres_gib=leaves*45*8/2**30))
        result.append(dict(level=level,dx_pc=width(level),mean_ic_mass_msun=m,
            reach={str(k):int(np.sum(cell>=k*m)) for k in (1,2,4,8)},
            max_m_refine_min_median_max=np.percentile(cell/m,[0,50,100]).tolist(),geometry=counts))
print(json.dumps(result,indent=2,allow_nan=False))
