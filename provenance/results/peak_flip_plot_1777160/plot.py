"""Compare the long-wave reversal with the frozen density growth prediction."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def read(name):
    return json.loads(Path(name).read_text())
main=read('response.json')
forecast=read('forecast.json')
expanded=read('harmonic.json')
for label in ('Q','N'):
    for k,v in main[label].items():
        np.testing.assert_allclose(expanded[label][k],v,rtol=1e-10,atol=1e-14)
for k,v in forecast['Q'].items():
    np.testing.assert_allclose(main['Q'][k],v,rtol=1e-10,atol=1e-14)
q=expanded['Q']
x=np.arange(4)
plt.rcParams.update({'font.size':11,'axes.labelsize':11,'legend.fontsize':10,'pdf.fonttype':42})
fig,(a,b)=plt.subplots(1,2,figsize=(9,4.2),sharex=True)
fig.subplots_adjust(left=.092,right=.97,top=.96,bottom=.24,wspace=.28)
blue='#126188'
red='#a23b24'
for ax in (a,b):
    ax.grid(axis='y',lw=.5,color='.86')
    ax.set_axisbelow(True)
    ax.tick_params(direction='in',top=True,right=True)
    ax.set_xlim(-.43,3.43)
    ax.set_xticks(x,['4–8','8–16','16–32','32–64'])
a.axhline(0,color='.55',lw=.8)
a.plot(x,main['N']['growth_r'],'s-',lw=1.9,color=blue,label='Newtonian gas')
a.plot(x,q['growth_r'],'o-',lw=1.9,color=red,label='QUMOND')
a.set_ylabel('Correlation of density growth')
a.set_ylim(-1.1,1.5)
a.set_yticks(np.arange(-1,1.1,.5))
a.text(.045,.94,'Long modes reversed',transform=a.transAxes,va='top')
a.legend(loc='center left',bbox_to_anchor=(.01,.43),frameon=False)
b.plot(x,1-np.array(q['difference_score']),'o-',lw=1.9,color=red,label='All initial modes')
b.plot(x,1-np.array(q['generated_score']),'s--',mfc='white',lw=1.6,color=blue,label='Long modes only')
b.set_yscale('log')
b.set_ylabel('Residual power / difference power')
b.set_ylim(.005,4)
b.text(.045,.94,'QUMOND prediction',transform=b.transAxes,va='top')
b.legend(loc='upper left',bbox_to_anchor=(.01,.86),frameon=False)
fig.text(.53,.12,'Fourier bands in units of 2π / (100 Mpc/h)',ha='center')
fig.text(.53,.035,'Baryon-only simulations from z = 99 to z = 48.98',ha='center',color='#444b53')
for ext in ('png','pdf'):
    fig.savefig('growth.'+ext,dpi=160)
