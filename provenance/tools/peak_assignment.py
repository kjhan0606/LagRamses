"""Measure dependence of the registered radial profiles on CDM mass assignment."""
from pathlib import Path
import json
import runpy
import numpy as np
import h5py

def weights(u):
    # Signed offset from the nearest cell centre, in grid spacings.
    return (.5*(.5-u)**2,.75-u*u,.5*(.5+u)**2)

test = np.linspace(-.5,.5,129)
w0,w1,w2 = weights(test)
np.testing.assert_allclose(w0+w1+w2,1.,atol=2e-15,rtol=0)
np.testing.assert_allclose(w2-w0,test,atol=2e-15,rtol=0)
np.testing.assert_allclose(w0+w2-test**2,.25,atol=2e-15,rtol=0)

s=runpy.run_path(str(Path(__file__).with_name('peak_shell_force.py')))
state=s['s']
n,dm,gas,potential,gradient=(state[k] for k in ('n','dm','gas','potential','gradient'))
gl,gq,unit,centre,offset,project,fit,norm,shells=(s[k] for k in
        ('gl','gq','unit','centre','offset','project','fit','norm','shells'))
ix=(slice(None),)+tuple((centre[:,None]+offset)%n)
def local(field):
    a=field[ix][None,:,:]*unit
    return a-a.mean(2,keepdims=True)
q=local(gq)
qrad=project(q)
inner=shells<=4
def compare(a):
    radial=project(a)
    beta=fit(a,q)
    alpha=fit(radial[:,inner],qrad[:,inner])
    outer=qrad[:,~inner]-alpha[:,None]*radial[:,~inner]
    return dict(ratio=float((norm(q)/norm(a))[0]),
                vector_residual=float((norm(q-beta[:,None,None]*a)/norm(q))[0]),
                inner_scale=float(alpha[0]),
                outer_residual=float((norm(outer)/norm(qrad[:,~inner]))[0]),
                inward_shells=int(np.sum(radial>0)))
fields={'cic':local(gl)}
# Add 1/12 cell^2 per axis to CIC's phase-averaged variance of 1/6.
# TSC has variance 1/4. This matches the second moment only.
matched=dm.copy()
for axis in range(3):
    matched += (np.roll(matched,1,axis)+np.roll(matched,-1,axis)-2*matched)/24
assert abs(matched.mean()-dm.mean())<1e-13
fields['smoothed_cic']=local(gradient(gas+potential(matched)))
del matched
tsc=np.zeros_like(dm)
with h5py.File('data.h5') as f:
    p=f['particles']
    for i in range(0,len(p['mass']),262144):
        sl=slice(i,i+262144)
        x=np.column_stack([p[f'x_{j}'][sl] for j in (1,2,3)]).astype(float)*n
        m=p['mass'][sl].astype(float)
        idx=np.floor(x).astype(int)
        w=weights(x-idx-.5)
        for j,k,h in np.ndindex(3,3,3):
            target=tuple(((idx+[j-1,k-1,h-1])%n).T)
            np.add.at(tsc,target,m*w[j][:,0]*w[k][:,1]*w[h][:,2])
mass=tsc.sum()
np.testing.assert_allclose(mass,state['dm_mass'],atol=0,rtol=1e-12)
fields['tsc']=local(gradient(gas+potential(tsc*n**3-mass)))
report={k:compare(v) for k,v in fields.items()}
for k in ('vector_residual','inner_scale','outer_residual'):
    np.testing.assert_allclose(report['cic'][k],s['report']['target'][k],atol=1e-12,rtol=0)
for k in ('cic','smoothed_cic'):
    change=fields['tsc']-fields[k]
    report[k]['tsc_shift_over_lcdm']=float((norm(change)/norm(fields[k]))[0])
    report[k]['tsc_shift_over_gap']=float((norm(change)/norm(q-fields[k]))[0])
    report[k]['tsc_shift_over_radial_gap']=float((norm(project(change))/norm(qrad-project(fields[k])))[0])
Path('assignment.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')

# Use the same signed, shell-averaged accelerations as the registered fit.
profile=np.loadtxt('profile.tsv')
np.testing.assert_allclose(profile[:,0],np.sqrt(shells))
def means(v):
    return project(v)[0]/np.sqrt(profile[:,1])
np.testing.assert_allclose(means(q),profile[:,4],rtol=1e-11,atol=0)
np.testing.assert_allclose(means(fields['cic']),profile[:,3],rtol=1e-11,atol=0)
out=[profile[:,0],profile[:,1],profile[:,2],means(q)]
labels=['radius_cells','count','gas','qumond']
for key,v in fields.items():
    a=means(v)
    err=means(q)-report[key]['inner_scale']*a
    weights=profile[~inner,1]
    ratio=np.sqrt((weights@err[~inner]**2)/(weights@means(q)[~inner]**2))
    np.testing.assert_allclose(ratio,report[key]['outer_residual'],rtol=1e-10,atol=0)
    labels.extend([key,key+'_prediction_error'])
    out.extend([a,err])
np.savetxt('radial.tsv',np.column_stack(out),delimiter='\t',header='\t'.join(labels))
