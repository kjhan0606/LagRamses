"""Compare equal volumes after one parent step for the actual step 276 stencil."""
import csv
import subprocess
import numpy as np


def internal(u):
    return u[...,4]-.5*np.sum(u[...,1:4]**2,axis=-1)/u[...,0]


old,reference=np.loadtxt('target.dat')
stencil=np.loadtxt('stencil.dat').reshape(6,6,6,21)
np.testing.assert_allclose(stencil[2,2,2,:5],old,rtol=1.e-12,atol=0)
assert internal(old)>0 and internal(stencil).min()>0
with open('cold.csv') as stream:
    prior={row['method']:row for row in csv.DictReader(stream) if float(row['dt'])==.085}
cases=[]
with open('cases.txt','x') as out:
    for mode in (0,1):
        for m,name in enumerate(('HLLC2','HLLC1','LLF1','LLF9'),1):
            for f in (1,2,4,8):
                print(len(cases),f,m,mode,file=out)
                cases.append((mode,name,f))
subprocess.run(['./driver'],check=True)
ids,budget=np.loadtxt('budgets.txt').T
np.testing.assert_array_equal(ids,np.arange(len(cases)))
assert np.isfinite(budget).all() and budget.max()<1.e-11
rows=[]
with open('states.bin','rb') as raw:
    for index,(mode,name,f) in enumerate(cases):
        u=np.fromfile(raw,count=f**3*5).reshape(5,-1).T
        assert u.shape==(f**3,5) and np.isfinite(u).all()
        thermal=internal(u)
        assert thermal.min()>0 and u[:,0].min()>0
        mean=u.mean(axis=0)
        if f==1 and mode==1:
            v=prior[name]
            np.testing.assert_allclose([thermal[0],mean[0]/old[0]-1],
                [float(v['target_internal']),float(v['target_density_fraction'])],atol=0,rtol=1.e-9)
            if name=='HLLC2':
                kick=.0425*(old[0]+reference[0])*stencil[2,2,2,18:]
                np.testing.assert_allclose(mean[1:4],reference[1:4]+kick,rtol=1.e-12,atol=0)
        vbar=mean[1:4]/mean[0]
        variance=.5*np.mean(u[:,0]*np.sum((u[:,1:4]/u[:,0,None]-vbar)**2,axis=1))
        np.testing.assert_allclose(internal(mean),thermal.mean()+variance,rtol=1.e-11,atol=0)
        e0=internal(old)
        rows.append(dict(frozen_force=mode,method=name,refinement=f,cells=len(u),
            density_change=mean[0]/old[0]-1,thermal_change=thermal.mean()/e0-1,
            velocity_variance_energy=variance/e0,restricted_change=internal(mean)/e0-1,
            minimum_thermal_ratio=thermal.min()/e0,maximum_thermal_ratio=thermal.max()/e0,
            fraction_below_initial=(thermal<e0).mean(),max_balance_error=budget[index]))
    assert not raw.read(1)
with open('transport.csv','x') as out:
    w=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
