"""Check whether one multiplier per centre reproduces both peculiar accelerations."""
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

def read(folder):
    root=Path(folder)
    s=json.loads((root/'summary.json').read_text())
    t=np.loadtxt(root/'fixed.tsv').reshape(2,343,10)
    assert np.isfinite(t).all()
    np.testing.assert_array_equal(t[0,:,:3],t[1,:,:3])
    np.testing.assert_array_equal(t[:,:,3],np.broadcast_to([[8],[16]],(2,343)))
    assert len(np.unique(t[0,:,:3],axis=0))==343
    ok=(t[:,:,4:]>0).all(axis=(0,2))
    assert ok.sum()==s['both_radii']['n']
    return s,t,ok

s,f,a=read('fine')
u,c,b=read('coarse')
np.testing.assert_array_equal(f[:,:,:4],c[:,:,:4])
np.testing.assert_allclose([s['a'],s['dx_kpc']],[u['a'],u['dx_kpc']],rtol=1e-10,atol=0)
both=a&b
data=np.stack([f[:,both],c[:,both]])
ratio=data[:,:,:,[6,8,8]]/data[:,:,:,[5,7,9]]
d=np.log10(ratio[:,1]/ratio[:,0])
assert d.shape==(2,both.sum(),3)
lo,hi=d.min((0,2)),d.max((0,2))
floor=np.maximum(0,np.maximum(lo,-hi))
def pct(x):
    return np.percentile(x,[10,50,90]).tolist()
report=dict(common=int(both.sum()),different_selection=int(sum(a!=b)),
            ratio_inner=pct(ratio[0,0,:,0]),ratio_outer=pct(ratio[0,1,:,0]),
            change=pct(d[0,:,0]),absolute_change=pct(abs(d[0,:,0])),
            absolute_dt_difference=pct(abs(d[0,:,0]-d[1,:,0])),
            estimator_spread=pct(np.ptp(d[0],axis=1)),
            positive=int(sum(lo>0)),negative=int(sum(hi<0)),
            minimum_absolute_change=pct(floor),above={str(t):int(sum(floor>t)) for t in (.02,.05,.10)})
# Check the influence of small denominators on the log ratios. Use all
# locations including outward forces to define a scale for each field.
scale=np.median(abs(np.stack([f,c])[:,:,:,4:]),axis=2,keepdims=True)
assert (scale>0).all()
strength=(data[:,:,:,4:]/scale).min(axis=(0,1,3))
report["strength_cuts"]={}
for cut in (.1,.25,.5,1.):
    keep=strength>=cut
    item=dict(n=int(sum(keep)),above_005=int(sum(floor[keep]>.05)),above_010=int(sum(floor[keep]>.1)))
    if keep.any():
        item.update(median_abs_change=float(np.median(abs(d[0,keep,0]))),
                    median_change=float(np.median(d[0,keep,0])))
    report["strength_cuts"][str(cut)]=item
np.savetxt('change.tsv',np.column_stack([f[0,both,:3],ratio[0,:,:,0].T,d[0],d[1],floor,strength]),delimiter='\t',
           header='x y z inner outer fine_flux fine_source fine_particle coarse_flux coarse_source coarse_particle floor_dex min_relative_strength')
plt.rcParams.update({'font.size':10,'legend.fontsize':10})
fig,ax=plt.subplots(figsize=(5.6,3.8),layout='constrained')
order=np.argsort(d[0,:,0])
x=np.arange(1,len(order)+1)
ax.axhline(0,color='0.45',lw=.8)
ax.vlines(x,lo[order],hi[order],color='#ce7636',lw=1.1,label='Range across six estimates')
ax.scatter(x,d[0,order,0],s=7,c='#18446b',label='Force integral, finer time step')
ax.legend(loc='upper left',frameon=False)
ax.set(xlabel='Location ranked by change',ylabel=r'$\Delta\log_{10}(g_{\rm Q}/g_{\Lambda{\rm CDM}})$ [dex]',xlim=(0,len(x)+1))
ax.text(.97,.04,'Same gas at $z=48.98$\n92.65 to 185.29 kpc',ha='right',va='bottom',transform=ax.transAxes)
for ext in ('pdf','png'):fig.savefig('change.'+ext,dpi=160)
print(json.dumps(report,allow_nan=False,indent=2))
