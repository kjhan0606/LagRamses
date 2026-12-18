"""Check overlap of weighted gas contrasts in the raw ICs and the first paired zoom outputs."""
import json
from pathlib import Path
import numpy as np
from qumond_peak_zoom_registration import cube

tab=np.loadtxt('paired.tsv')
assert tab.shape==(686,11) and np.isfinite(tab).all()
assert len(set(map(tuple,tab[:,:4])))==686
centre=np.array(json.loads(Path('target.json').read_text())['shifted_box'])*16384
np.testing.assert_array_equal(centre,[8224]*3)
report={}
rows=[]
for R in (8,16):
    sample=tab[tab[:,3]==R]
    indices=sample[:,:3].astype(int)
    np.testing.assert_array_equal(indices,sample[:,:3])
    assert len(indices)==343 and abs(indices).max()==48
    grid=np.indices((2*R,)*3).reshape(3,-1).T-R
    w=np.maximum(0.,1-((grid+.5)**2).sum(1)/R**2)**3
    np.testing.assert_allclose(w.sum(),64*np.pi*R**3/315,rtol=.001)
    locals_={}
    for model,col in [('l',4),('q',7)]:
        root=Path(model)
        field,h=cube(root/'ic14/ic_deltab')
        delta=field.T
        assert delta.shape==tuple(h[:3]) and np.isfinite(delta).all() and delta.min()>-.9
        np.testing.assert_allclose([h[7],h[8],h[10],h[11]],[.01,.315 if model=='l' else .0493017,67.36,.0493017],rtol=1e-6)
        x0=np.array(h[4:7])/h[3]
        np.testing.assert_allclose(x0,np.rint(x0),atol=.002,rtol=0)
        start=(centre-np.rint(x0)).astype(int)
        assert (start>=64).all() and (start+64<=delta.shape).all()
        initial=[]
        for c in indices:
            idx=tuple((start+c+grid).T)
            initial.append(w@delta[idx]/w.sum())
        del field,delta
        fields=dict(tuple(p.strip() for p in line.split('=')) for line in (root/'output_00001/info_00001.txt').read_text().splitlines() if line.count('=')==1)
        a,ob,length,time=[float(fields[k]) for k in ('aexp','omega_b','unit_l','unit_t')]
        np.testing.assert_allclose([a,ob],[.01007596192292711,.0493017],rtol=1e-7)
        # gas = sum(W*(rho-rho_mean))*1.5*Omega_m*a*unit/(n*pi*R^2)
        factor=1.5*ob*a*(length/time**2/100)*w.sum()/(16384*np.pi*R**2)
        locals_[model]=np.asarray(initial),sample[:,col]/factor
    res=report[str(R)]={}
    for stage,name in enumerate(('initial','evolved')):
        l,q=locals_['l'][stage],locals_['q'][stage]
        pos=(l>0)&(q>0)
        ratio=l[pos]/q[pos]
        entry=res[name]=dict(positive_l=int((l>0).sum()),positive_q=int((q>0).sum()),
              positive_both=int(pos.sum()),gas_only_match=int((abs(np.log10(ratio))<=.1).sum()),
              l_over_q_p10_p50_p90=np.percentile(ratio,[10,50,90]).tolist(),
              rms_l_over_q=float(np.linalg.norm(l)/np.linalg.norm(q)),
              cosine=float(np.vdot(l,q)/np.linalg.norm(l)/np.linalg.norm(q)))
        if stage==1:
            entry['full_match']=int(sample[:,10].sum())
            np.testing.assert_allclose(ratio,sample[pos,4]/sample[pos,7],rtol=1e-7)
    for k,(before,after) in locals_.items():
        res[k+'_relative_change']=float(np.linalg.norm(after-before)/np.linalg.norm(before))
    rows.append(np.column_stack([sample[:,:4],*locals_['l'],*locals_['q']]))
np.savetxt('contrast.tsv',np.vstack(rows),delimiter='\t',header='x y z R lcdm_initial lcdm_evolved q_initial q_evolved')
print(json.dumps(report,indent=2,allow_nan=False))
