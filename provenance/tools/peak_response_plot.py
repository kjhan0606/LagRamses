"""Compare acceleration increments and gas response with identical line selections per test."""
from pathlib import Path
import json
import csv
import numpy as np
import matplotlib.pyplot as plt

def load(name):
    return json.loads(Path(name+'.json').read_text())

triple=load('triple')
v=load('velocity')
qn=load('paired')
ql=load('cosmology')
dx=triple['metadata']['q']['dx_kpc']
assert triple['cells']==ql['common_cells']
assert v['cells']==qn['common_cells']['6']
np.testing.assert_allclose(v['aexp'],triple['metadata']['q']['aexp'],rtol=1e-12)
rows=[]
for sep in ('1','4','16'):
    for layer in ('1','3','6'):
        t=triple['increments'][sep][layer]
        n=qn['increments_ms2'][sep][layer]
        l=ql['increments_ms2'][sep][layer]
        r=v['increments'][sep][layer]
        assert t['pairs']==l['pairs'] and r['pairs']==n['pairs']
        np.testing.assert_allclose([t['q_over_l'],t['q_l_cosine']],[l['ratio'],l['cosine']],rtol=1e-10)
        np.testing.assert_allclose(t['q_over_n']*t['n_over_l'],t['q_over_l'],rtol=1e-12)
        # Independent check of force differences inferred from the two-field moments.
        force=np.sqrt(n['q_rms']**2+n['reference_rms']**2-2*n['cosine']*n['q_rms']*n['reference_rms'])
        time=dx*16384*3.0856775814913673e19/v['velocity_unit_m_s']
        np.testing.assert_allclose(r['impulse_rms_m_s'],force*time*v['dt_code'],rtol=1e-9,atol=0)
        rows.append(dict(pc=int(sep)*dx*1000,removed=int(layer)-1,
                         q_n=t['q_over_n'],q_l=t['q_over_l'],n_l=t['n_over_l'],
                         scalar_residual=np.sqrt(1-max(t['q_n_cosine'],0)**2),
                         velocity_ratio=r['ratio'],velocity_cosine=r['cosine'],
                         impulse_residual=r['residual_over_impulse']))
with open('comparison.csv','x') as fp:
    writer=csv.DictWriter(fp,fieldnames=rows[0].keys(),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
plt.rcParams.update({'font.size':11,'pdf.fonttype':42})
fig,(a,b)=plt.subplots(1,2,figsize=(8.6,3.65))
fig.subplots_adjust(left=.105,right=.974,bottom=.19,top=.97,wspace=.35)
x=[r['pc'] for r in rows if r['removed']==5]
for ax in (a,b):
    ax.set_xscale('log')
    ax.set_xlim(61,2100)
    ax.set_xticks(x,labels=[f'{z:.0f}' for z in x])
    ax.set_xlabel('Proper separation (pc)')
    ax.tick_params(direction='in',which='both',top=True,right=True)
    ax.grid(axis='y',color='.90')
    ax.set_axisbelow(True)
a.set_yscale('log')
a.set_ylim(1e-16,2e-10)
a.set_ylabel(r'RMS $\Delta g$ (m s$^{-2}$)')
for key,name,color,marker in [('l',r'$\Lambda$CDM','#354461','s'),('q','QUMOND','#b94d25','o'),('n','Newtonian gas','#007668','^')]:
    y=[u['6']['rms_ms2'][key] for u in triple['increments'].values()]
    a.plot(x,y,marker=marker,label=name,color=color)
a.legend(loc='upper left',frameon=False,handlelength=1.2,labelspacing=.25)
b.set_ylabel('Relative residual (%)')
b.set_ylim(bottom=0,top=max(18,165*max(max(r['scalar_residual'],r['impulse_residual']) for r in rows)))
for k,name,c,m in [('scalar_residual','Scaled Newtonian force','#007668','^'),('impulse_residual','Velocity from final force','#b94d25','o')]:
    b.plot(x,[100*r[k] for r in rows if r['removed']==5],marker=m,label=name,color=c)
b.legend(loc='upper left',frameon=False,handlelength=1.2)
for ext in ('pdf','png'):
    fig.savefig('response.'+ext,dpi=170)
