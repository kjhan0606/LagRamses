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
                print(len(cases),f,m,mode,0,file=out)
                cases.append((mode,name,f,0))
            print(len(cases),2,m,mode,1,file=out)
            cases.append((mode,name,2,1))
subprocess.run(['./driver'],check=True)
ids,budget,failed,e_min=np.loadtxt('budgets.txt').T
np.testing.assert_array_equal(ids,np.arange(len(cases)))
assert np.isfinite(budget).all() and budget.max()<1.e-11
matrix=np.fromfile('mapping.bin').reshape(125,-1)
assert matrix.shape==(125,451) and np.isfinite(matrix).all()
par=matrix[:,:18]
target=62
np.testing.assert_allclose(par[target,:5],old,rtol=1.e-12,atol=0)
theta=matrix[:,306]
assert ((0<=theta)&(theta<=1)).all()
reports=[]
for label,start in [('conserved',18),('limited',162),('primitive',307)]:
    child=matrix[:,start:start+144].reshape(125,18,8).transpose(0,2,1)
    assert (child[...,0]>0).all()
    error=(child.mean(axis=1)-par)/np.maximum(abs(par),1.e-30)
    np.testing.assert_allclose(error[:,:4],0,atol=2.e-11)
    if label!='primitive':
        np.testing.assert_allclose(error[:,4:],0,atol=2.e-11)
    if label=='conserved':
        initial=child
    if label=='limited':
        np.testing.assert_array_equal(child[:,:,[0,*range(5,18)]],initial[:,:,[0,*range(5,18)]])
        assert (internal(child)>0).all()
    ratio=internal(child)/internal(par)[:,None]
    change=(child[...,4].mean(axis=1)-par[:,4])/internal(par)
    reports.append(dict(mode=label,parents=len(par),invalid_parents=int((ratio.min(axis=1)<=0).sum()),
        invalid_children=int((ratio<=0).sum()),target_invalid=int((ratio[target]<=0).sum()),
        min_target_ratio=ratio[target].min(),target_mean_ratio=ratio[target].mean(),
        max_abs_energy_change=np.max(abs(change)),target_energy_change=change[target],
        limited_parents=int((theta<1).sum()) if label=='limited' else '',
        target_theta=theta[target] if label=='limited' else ''))
with open('refinement.csv','x') as out:
    w=csv.DictWriter(out,fieldnames=list(reports[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(reports)
rows=[]
trials=[]
with open('states.bin','rb') as raw:
    for index,(mode,name,f,interp) in enumerate(cases):
        u=np.fromfile(raw,count=f**3*5).reshape(5,-1).T
        assert u.shape==(f**3,5) and np.isfinite(u).all()
        thermal=internal(u)
        if interp:
            trials.append(dict(frozen_force=mode,method=name,failed_step=int(failed[index]),
                minimum_active_internal=e_min[index],target_min_ratio=thermal.min()/internal(old),
                target_mean_change=thermal.mean()/internal(old)-1,
                restricted_change=internal(u.mean(axis=0))/internal(old)-1,
                max_balance_error=budget[index]))
            continue
        assert failed[index]==0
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
with open('limited.csv','x') as out:
    w=csv.DictWriter(out,fieldnames=list(trials[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(trials)
