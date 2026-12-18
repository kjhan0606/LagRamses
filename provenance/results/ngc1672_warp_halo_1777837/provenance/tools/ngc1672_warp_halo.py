"""Bound the best three-radius projected-speed match over continuous NFW halos."""
import csv
import json
import numpy as np
from ngc2403_external_halo import halo_structure,dm_v2,M_PER_KPC

angles=np.array([120,152,184])
R=angles*np.pi/(180*3600)*19.4*1000
factor=R*M_PER_KPC/1e6

def measured(path, baseline=False):
    with open(path,newline='') as f:
        rows=[x for x in csv.DictReader(f) if x['case']=='measured' and (not baseline or int(x['mesh'])==768)]
    assert len(rows)==9
    x,=[x for x in rows if float(x['stellar_offset'])==0 and float(x['concentration_offset'])==0]
    return x

def field(row,model):
    x=np.asarray([float(row[f'{model}_{a}_ms2']) for a in angles])
    assert (x>0).all()
    return x
base=measured('baseline.csv',True)
q=np.sqrt(field(base,'q')*factor)*np.sin(np.deg2rad(42.6))
old=json.load(open('continuous.json'))
lo,hi=old['mass_range_msun']
assert 1e9<lo<hi<1e14
N=512
dm=np.log(hi/lo)/N
m=np.geomspace(lo,hi,N+1)[:,None,None]
dc=np.linspace(-.11,.11,N+1)[None,:,None]
rh,c=halo_structure(m,dc)
assert rh.min()>R.max()
dark=dm_v2(R,m,rh,c)
assert dark.shape==(N+1,N+1,3) and dark.min()>0

def refine(b, projection):
    # Monotonic speed at each radius encloses all halo values in each cell.
    def evaluate(x,y):
        mass=lo*np.exp(x*dm)
        radius,con=halo_structure(mass,-.11+.22*y/N)
        vel=np.sqrt(b*factor+dm_v2(R,mass[:,None],radius[:,None],con[:,None]))*projection
        return vel,mass,con
    def lower_distance(low,high):
        return np.maximum(0,np.maximum(low-q,q-high)).max(axis=-1)
    grid=np.sqrt(b*factor+dark)*projection
    assert (np.diff(grid,axis=0)>0).all() and (np.diff(grid,axis=1)>0).all()
    bound=lower_distance(grid[:-1,:-1],grid[1:,1:])
    errors=np.max(abs(grid-q),axis=2)
    i,j=np.unravel_index(errors.argmin(),errors.shape)
    upper=float(errors[i,j]);solution=(grid[i,j],float(m[i,0,0]),float(c[i,j,0]))
    x,y=np.nonzero(bound<=upper+1e-9)
    width=1.
    for _ in range(20):
        assert 0<len(x)<1000000
        v,ms,cs=evaluate(x+width/2,y+width/2)
        error=np.max(abs(v-q),axis=1);k=error.argmin()
        if error[k]<upper:
            upper=float(error[k]);solution=(v[k],float(ms[k]),float(cs[k]))
        low=evaluate(x,y)[0]; high=evaluate(x+width,y+width)[0]
        d=lower_distance(low,high)
        lower=max(0.,float(d.min())-1e-9)
        assert lower<=upper
        if upper-lower<.001:
            return lower,upper,solution
        width/=2;keep=d<=upper+1e-9
        x=np.concatenate([x[keep]+width*i for i in (0,0,1,1)])
        y=np.concatenate([y[keep]+width*j for j in (0,1,0,1)])
    raise RuntimeError('Speed interval unresolved')

out={'halo_mass_range_msun':[lo,hi], 'concentration_offset_dex':[-.11,.11],
     'reference_q_los_kms':q.tolist(), 'cases':{}}
for name,amp,row in (('flat',0,base),('positive',.35,measured('positive.csv')),
                     ('negative',-.35,measured('negative.csv')),
                     ('plus075',.75,measured('plus075.csv')),('plus100',1.,measured('plus100.csv')),
                     ('candidate',.6175,measured('candidate.csv'))):
    b=field(row,'b')
    projection=np.sin(np.deg2rad(42.6+np.array([0,amp,0])))
    lower,upper,(velocity,mass,con)=refine(b,projection)
    np.testing.assert_allclose(np.max(abs(velocity-q)),upper,rtol=0,atol=1e-10)
    out['cases'][name]={'best_maximum_mismatch_bounds_kms':[lower,upper],
        'witness_m200_msun':mass,'witness_c200':con,'witness_los_kms':velocity.tolist(),
        'witness_h_minus_q_kms':(velocity-q).tolist()}
with open('continuous_bounds.csv',newline='') as f:
    refs=[r for r in csv.DictReader(f) if r['geometry']=='phangs_geometry' and r['grid']=='768_192' and r['case']=='measured']
assert len(refs)==1
ref=[float(refs[0]['speed_lower_kms']),float(refs[0]['speed_upper_kms'])]
# Flat-geometry bounds in the earlier file are in the disc plane.
flat=out['cases']['flat']['best_maximum_mismatch_bounds_kms']
assert flat[0] <= ref[1]*np.sin(np.deg2rad(42.6))+1e-3
assert flat[1] >= ref[0]*np.sin(np.deg2rad(42.6))-1e-3
print(json.dumps(out,indent=2,allow_nan=False))
