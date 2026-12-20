"""DDO 154. Check box size, midplane sampling and ring statistic at M/L 0.5."""
from pathlib import Path
import json
import numpy as np
from scipy.ndimage import map_coordinates
from ddo154_gas_structure import base,gas,sigma,conversion,source,stars,solve_disc,UNITS_TIME_S,angles
from ngc2403_fr02_periodic_boxes import KPC_CM

profiles = np.genfromtxt("profiles.csv",delimiter=",",names=True)
pairs = np.genfromtxt("experiments.csv",delimiter=",",names=True)
L = source["unit_length_cm"]
theta = np.arange(256)*2*np.pi/256
dirs = np.array([np.cos(theta),np.sin(theta)])

def radial(plane,dx):
    n = len(plane)
    xy = n-.5+base.r[None,:,None]*KPC_CM*dirs[:,None,:]/(L*dx)
    grid = np.pad(plane,((n,0),(n,0)),mode='symmetric')
    g = np.zeros((len(base.r),256))
    for k,d in enumerate(dirs):
        gradient = (8*(np.roll(grid,-1,k)-np.roll(grid,1,k))
                    -np.roll(grid,-2,k)+np.roll(grid,2,k))/(12*dx)
        g += d*map_coordinates(gradient,xy,order=1,mode='grid-wrap')
    return g*L/UNITS_TIME_S**2*1e10

def U(a,i,j):
    return np.sqrt(a[j]/base.scale[j])-np.sqrt(base.r[j]/base.r[i])*np.sqrt(a[i]/base.scale[i])

out=[]
for h in base.heights:
    contract = dict(source,gas_exp_scaleheight_code=h/64)
    p = profiles[(profiles["h"]==h)&(profiles["ml"]==.5)]
    np.testing.assert_array_equal(p["r"],angles)
    np.testing.assert_allclose(p["original"]*conversion,sigma,rtol=1.e-11,atol=0)
    for changed in (0,1):
        trial = gas.copy()
        if changed:
            trial[:-1,1]=(p["adjusted"]*conversion).repeat(2)
        for box,mesh in ((64,512),(64,1024),(128,1024)):
            print(h,changed,box,mesh,flush=True)
            dx=box/(64.*mesh)
            fields=[]
            def sample(phi,v):
                g0 = radial(phi[:,:,0],dx)
                g1 = radial(phi[:,:,1],dx)
                # Fit g = a + b z^2 at z=dx/2 and z=3dx/2.
                mid = (9*g0-g1)/8
                a = np.median(g0[:,::4],axis=1)
                np.testing.assert_allclose(a,np.square(v)*base.scale,rtol=1e-10,atol=0)
                fields.append(dict(median64=a,median256=np.median(g0,axis=1),mean256=g0.mean(axis=1),
                                   plane256=np.median(mid,axis=1),plane_mean256=mid.mean(axis=1)))
            solve_disc(stars,trial,contract,.5,mesh//2,base.r,UNITS_TIME_S,4,dx=dx,sample_field=sample)
            b,q = fields
            if not changed:
                np.testing.assert_allclose([b['median64'],q['median64']],base.A[h,(box,mesh)],rtol=1e-9,atol=0)
            for i,j in base.pairs:
                if changed and box==64:
                    row,=pairs[(pairs["ml"]==.5)&(pairs["mesh"]==mesh)&(pairs["h"]==h)&(pairs["inner"]==base.angles[i])]
                    np.testing.assert_allclose([b["median64"][i],b["median64"][j],U(q["median64"],i,j)],
                                               [row["bi"],row["bo"],row["U_Q"]],rtol=1.e-9,atol=0)
                for k,g in b.items():
                    u=U(q[k],i,j)
                    scalar=U(.5*g*(1+np.sqrt(1+480/g)),i,j)
                    out.append(dict(h=h,adjusted=changed,inner=base.angles[i],box=box,mesh=mesh,
                                    estimator=k,offset=np.log10(g[j]/g[i]),Q=u,scalar=scalar,gap=u-scalar))
assert len(out)==120
base.write_csv("midplane.csv",out)
summary={}
for changed in (0,1):
    sub=[r for r in out if r['adjusted']==changed]
    def ref(r,box,mesh):
        t,=[s for s in sub if (s['h'],s['inner'],s['box'],s['mesh'],s['estimator'])==
                 (r['h'],r['inner'],box,mesh,'median64')]
        return t
    fine=[r for r in sub if r['box']==64 and r['mesh']==1024]
    summary[str(changed)] = dict(
        max_box_change=max(abs(r['Q']-ref(r,64,512)['Q']) for r in sub if r['box']==128 and r['estimator']=='median64'),
        max_fine_sampling_change=max(abs(r['Q']-ref(r,64,1024)['Q']) for r in fine),
        max_fine_offset=max(abs(r['offset']) for r in fine),
        span={key:base.span([s[key] for s in sub]) for key in ("Q","scalar","gap")})
Path('summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
print("DDO154_MIDPLANE_VERIFIED")
