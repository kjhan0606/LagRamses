"""Compare gas and dynamical monopoles only on common physical apertures."""
import json
from pathlib import Path
import numpy as np

def load(branch):
    d=Path(branch)
    info=json.loads((d/'summary.json').read_text())
    values=np.loadtxt(d/'gravity.tsv',ndmin=2)
    assert values.shape[1] in (7,9) and np.isfinite(values).all()
    entries={tuple(row[:4]):row[4:7] for row in values}
    assert len(entries)==len(values)
    for r in (8,16):
        assert sum(k[3]==r for k in entries)==info[str(r)]['n']
    return info,entries

lm,l=load('l')
qm,q=load('q')
assert (lm['mode'],qm['mode']) in [('l','q'),('early','qzoom'),('nzoom','qzoom')]
first_label='newton' if lm['mode']=='nzoom' else 'lcdm'
if lm.get('interface_exclusion_cells',0) != qm.get('interface_exclusion_cells',0):
    raise ValueError('The two models use different interface exclusions')
for name in ('a','dx_kpc'):
    np.testing.assert_allclose(lm[name],qm[name],rtol=1e-10,atol=0)
result=dict(a=lm['a'],cell_kpc=lm['dx_kpc'],interface_exclusion_cells=lm.get('interface_exclusion_cells',0))
all_rows=[]
for R in (8,16):
    keys=sorted(k for k in l.keys()&q.keys() if k[3]==R)
    if not keys: raise ValueError('No shared locations')
    x,y=[np.stack([t[k] for k in keys]) for t in (l,q)]
    # Keep signed accelerations. Ratios require positive gas and both
    # dynamical estimates on both sides.
    mask=(x>0).all(1)&(y>0).all(1)
    matched=np.zeros(len(keys),bool)
    matched[mask]=np.abs(np.log10(x[mask,0]/y[mask,0]))<=.1
    row=dict(common=len(keys),radius_kpc=R*lm['dx_kpc'],positive=int(mask.sum()),
             matched=int(matched.sum()),gas_sign_disagreement=int(sum(x[:,0]*y[:,0]<0)))
    for k,t in [(first_label,x),('qumond',y)]:
        row[k]=dict(positive_gas=int(sum(t[:,0]>0)),positive_total=int(sum(t[:,1]>0)),
                    alternative_flips=int(sum(t[:,1]*t[:,2]<0)))
    if matched.any():
        a,b=x[matched],y[matched]
        contrast=np.log10(b[:,1]/a[:,1])
        alt=np.log10(b[:,2]/a[:,2])
        row.update(total_log_ratio_p10_p50_p90=np.percentile(contrast,[10,50,90]).tolist(),
                   alternative_p10_p50_p90=np.percentile(alt,[10,50,90]).tolist(),
                   direction_changes=int(sum(contrast*alt<0)))
    result[str(R)]=row
    all_rows.append(np.column_stack([keys,x,y,matched]))
np.savetxt('paired.tsv',np.vstack(all_rows),delimiter='\t',header=f'x y z radius gbar_{first_label} gtot_{first_label} alt_{first_label} gbar_q gtot_q alt_q matched')
print(json.dumps(result,indent=2,allow_nan=False))
