"""Compare the field equation and its scalar approximation for DDO 154."""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

def read(name):
    return np.genfromtxt(name+'.csv', delimiter=',', names=True)

def one(data, **kw):
    for k,v in kw.items():
        data = data[data[k]==v]
    row, = data
    return row

experiments,pairs,fields = map(read,('experiments','pairs','fields'))
rows = []
for trial in experiments:
    h,ml,mesh,i,j = [trial[k] for k in ('h','ml','mesh','inner','outer')]
    original = one(pairs,height=h,mesh=mesh,ml=ml,inner=i,outer=j)
    a,b = [one(fields,height=h,mesh=mesh,ml=ml,arcsec=x) for x in (i,j)]
    scale = 1e18/(3.0856775814913673e19*np.array([i,j])*4040*np.pi/648000)
    def U(g):
        x,y = np.sqrt(np.array(g)/scale)
        return y-np.sqrt(j/i)*x
    def algebraic(g):
        return U(.5*g*(1+np.sqrt(1+480/g)))
    old = np.array([a['b'],b['b']])
    test = np.array([trial['bi'],trial['bo']])
    q0 = U([a['q'],b['q']])
    q1 = U([trial['qi'],trial['qo']])
    np.testing.assert_allclose([q0,q1],[original['dv'],trial['U_Q']],rtol=0,atol=1e-10)
    u0,u1 = algebraic(old),algebraic(test)
    if mesh==1024:
        assert abs(u1)<1.e-9 and abs(trial['U_emp'])<1.e-9
    rows.append(dict(mesh=mesh,h=h,ml=ml,inner=i,outer=j,qumond=q0,scalar=u0,
                     geometry=q0-u0,qumond_equal=q1,scalar_equal=u1,geometry_equal=q1-u1,
                     geometry_change=(q1-u1)-(q0-u0),max_width=trial['max_width']))
assert len(rows)==24
with open('comparisons.csv','x',newline='') as f:
    w = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
fine = [r for r in rows if r['mesh']==1024]
summary = {k:[float(min(r[k] for r in fine)),float(max(r[k] for r in fine))]
           for k in ('qumond','scalar','geometry','qumond_equal','scalar_equal','geometry_change')}
summary['within_quarter'] = sum(int(r['max_width']<=.25) for r in fine)
Path('summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')

plt.rcParams.update({'font.size':10,'xtick.direction':'in','ytick.direction':'in','pdf.fonttype':42})
fig,axes=plt.subplots(1,2,figsize=(7.25,3.45),sharey=True,gridspec_kw={'wspace':0})
fig.subplots_adjust(left=.115,right=.99,bottom=.20,top=.98)
for ax,i in zip(axes,(150,180)):
    ax.axhline(0,color='.4',lw=.85,zorder=0)
    ax.axvline(1.5,color='.8',lw=.8,zorder=0)
    ax.set(xlim=(-.55,3.55),ylim=(-2.1,5.45),yticks=[-2,-1,0,1,2,3,4,5])
    ax.tick_params(right=True,top=True,pad=4)
    ax.text(.5,.95,f'{i}″ and {i+90}″',transform=ax.transAxes,ha='center',va='top')
    for k,col,marker,label in [('qumond','#0b6281','o','QUMOND'),('scalar','#ba5125','s',r'$\nu(g_{\rm bar}/a_0)\,g_{\rm bar}$')]:
        for idx,h in enumerate((.2,.65)):
            r, = [v for v in fine if v['inner']==i and v['h']==h and v['ml']==.5]
            x=2*idx+np.arange(2)
            y=[r[k],r[k+'_equal']]
            ax.plot(x,y,marker=marker,color=col,ms=6,lw=1.4,label=label if idx==0 else None)
    ax.set_xticks(range(4),['Input','Equal','Input','Equal'])
    for x,h in zip((.25,.75),('0.20','0.65')):
        ax.text(x,-.16,rf'$h_{{\rm gas}}={h}$ kpc',transform=ax.transAxes,ha='center',va='center')
    ax.legend(loc='upper center',bbox_to_anchor=(.5,.865),ncol=2,frameon=False,
              columnspacing=1,handlelength=1.3,borderaxespad=0,handletextpad=.45)
axes[0].set_ylabel(r'$V_{\rm out}-\sqrt{R_{\rm out}/R_{\rm in}}\,V_{\rm in}$ (km s$^{-1}$)')
for suffix in ('png','pdf'):
    fig.savefig('equal.'+suffix,dpi=180)
