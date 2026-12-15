"""Validate the contrasts against raw ring accelerations and compare sensitivities."""
import csv
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ngc2403_external_halo import write_table

root,out = map(Path,sys.argv[1:])
out.mkdir()
def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))
values = {}
radii = [1.24,2.06,2.89]
for job in ('field_1755705','refine_1755712','mass_1755727'):
    folder = root/('ddo168_'+job)/'products'
    mass = job.startswith('mass')
    cols = ['map','inc']+(['logm','halo'] if mass else ['box','cells'])
    curves = read(folder/('accelerations.csv' if mass else 'curves.csv'))
    for record in read(folder/'bends.csv'):
        key = tuple(record[k] for k in cols)
        rows = sorted([d for d in curves if tuple(d[k] for k in cols)==key],
                      key=lambda d:float(d['r_kpc']))
        assert [float(d['r_kpc']) for d in rows]==radii
        for k in ('bar','qumond','nfw'):
            logs = np.log10([float(d[k if mass else k+'_ms2']) for d in rows])
            expected = logs[1]-np.interp(2.06,[1.24,2.89],logs[[0,2]])
            np.testing.assert_allclose(float(record[k]),expected,atol=1e-12,rtol=0)
        gap = float(record['qumond'])-float(record['nfw'])
        assert abs(gap-float(record['gap']))<1e-12 and key not in values
        values[key] = gap
assert len(values)==32
order = [('32','128'),('32','256'),('48','384'),('32','512'),
         ('7.73','linked'),('7.77','linked'),('7.73','fixed'),('7.77','fixed')]
rows = []
plt.rcParams.update({'font.size':10})
fig, axes = plt.subplots(1,2,figsize=(8.2,4.4),gridspec_kw={'wspace':0})
for ax,inc in zip(axes,('46.5','63.0')):
    ax.axvline(0,color='#576878',lw=1)
    ax.axhline(3.5,color='0.75',ls='--',lw=.8)
    ax.text(.04,.95, 'DDO 168    '+inc+'°', transform=ax.transAxes,va='top')
    for name,color,marker,offset in [('NA','#006f78','o',.09),('R','#be5918','s',-.09)]:
        y = np.array([values[name,inc,*case] for case in order])
        ax.scatter(y, np.arange(8)[::-1]+offset,marker=marker,color=color,s=25,
                   label='Natural' if name=='NA' else 'Robust')
        rows.append(dict(map=name,inc=inc,base=y[1],fine=y[3],wide=y[2],
                         fine_minus_base=y[3]-y[1],wide_minus_base=y[2]-y[1],
                         min_mass=min(y[4:]),max_mass=max(y[4:])))
    ax.set_yticks(range(8), ['7.77 fixed','7.73 fixed','7.77 linked','7.73 linked',
                             '32 kpc, 512³','48 kpc, 384³','32 kpc, 256³','32 kpc, 128³'])
    ax.set_ylim(-1.65,8.55)
    ax.set_xlabel('QUMOND − NFW bend (dex)')
    ax.tick_params(direction='in',top=True,right=True)
    ax.legend(loc='lower center',ncol=2,frameon=False,handletextpad=.3,columnspacing=.7)
axes[1].tick_params(labelleft=False)
limit = max(abs(v) for v in values.values())*1.17
for ax in axes:
    ax.set_xlim(-limit,limit)
    ax.set_xticks(np.linspace(-.8*limit,.8*limit,3))
    ax.xaxis.set_major_formatter('{x:.3f}')
fig.subplots_adjust(left=.19,right=.98,top=.98,bottom=.15)
fig.savefig(out/'comparison.png',dpi=160)
fig.savefig(out/'comparison.pdf')
write_table(out/'effects.csv',rows)
