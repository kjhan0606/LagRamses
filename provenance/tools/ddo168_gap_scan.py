"""Sensitivity ranges of DDO 168 predictions relative to published velocity errors."""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from rar_relative_angle import read, write_table

base,out = map(Path,sys.argv[1:])
out.mkdir()
rows = []
for i,inc in enumerate([46.5,51.,54.,57.,60.,63.,66.,69.]):
    folder = base/f'ddo168_inclinations_1756144_{i}'/'products'
    data = read(folder/'summary.csv')
    profiles = read(folder/'profiles.csv')
    for p in (0.,.5,.9):
        group = [d for d in data if float(d['rho'])==p]
        assert len(group)==32 and all(float(d['inc'])==inc for d in group)
        def values(key):
            return np.array([float(d[key]) for d in group])
        obs,sigma = values('obs')[0],values('sigma')[0]
        assert np.all(values('sigma')==sigma) and np.all(values('obs')==obs)
        gaps = {}
        for d in group:
            key = (d['map'],d['centre'],int(d['cells']))
            assert key not in gaps
            gaps[key] = float(d['gap'])
            r,v,e = np.array([[float(t[k]) for k in ('r','observed','error')] for t in profiles
                              if all(t[k]==d[k] for k in ('map','centre','cells'))]).T
            np.testing.assert_array_equal(r,[1.24,2.06,2.89])
            z = np.log10(v**2/r)
            np.testing.assert_allclose(z[1]-np.interp(r[1],r[::2],z[::2]),obs,atol=1e-13)
        fine = np.array([v for (m,c,n),v in gaps.items() if n==512])
        mesh = max(abs(v-gaps[m,c,256]) for (m,c,n),v in gaps.items() if n==512)
        row = dict(inc=inc,rho=p,obs=obs,sigma=sigma,mesh=mesh,fine_min=fine.min(),fine_max=fine.max(),
                   max_sep=values('separation').max())
        for k in ('gap','qumond','nfw','q_res','h_res'):
            row[k+'_min'],row[k+'_max'] = values(k).min(),values(k).max()
        rows.append(row)
write_table(out/'scan.csv',rows)
diagonal = [d for d in rows if d['rho']==0]
def y(k):
    return np.array([d[k] for d in diagonal])
x = y('inc')
fig,(a,b) = plt.subplots(2,1,figsize=(7,6.3),sharex=True,gridspec_kw={'hspace':0})
for ax in (a,b):
    ax.axvspan(57,69,color='#f3f1eb',zorder=-3)
    ax.axhline(0,color='.6',lw=.8)
    ax.tick_params(direction='in',top=True,right=True)
    ax.set_xlim(44,71)
    ax.set_xticks(x)
for k,offset,color,label in [('qumond',-.33,'#006c77','QUMOND'),('nfw',.33,'#c45014','Baryons + NFW')]:
    a.vlines(x+offset,y(k+'_min'),y(k+'_max'),color=color,lw=4,label=label)
a.axhspan(obs-diagonal[0]['sigma'],obs+diagonal[0]['sigma'],color='#c7d6ef',alpha=.65,label='SPARC ±1σ (diagonal)')
a.axhline(obs,color='#334a80',ls='--')
a.set_ylim(min(y('qumond_min').min(),y('nfw_min').min())-.012,obs+diagonal[0]['sigma']+.043)
a.legend(loc='upper center',ncol=3,frameon=False,fontsize=10,columnspacing=1)
a.set_ylabel('Bend (dex)')
b.vlines(x,y('gap_min'),y('gap_max'),color='#51407f',lw=4)
b.set_ylabel('QUMOND − NFW (dex)')
b.margins(y=.32)
b.text(.03,.94,'DDO 168   |   2.06 kpc   |   Matched differences',transform=b.transAxes,va='top',fontsize=10)
b.set_xlabel('Disc inclination (degrees)')
fig.savefig(out/'scan.png',dpi=150,bbox_inches='tight')
fig.savefig(out/'scan.pdf',bbox_inches='tight')
