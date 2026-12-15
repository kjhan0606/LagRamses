"""Separate field reversal symmetry and periodic box effects on the relative turn."""
import csv
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ngc2403_external_halo import write_table

base,out = map(Path,sys.argv[1:])
out.mkdir()
def rms(x):
    return np.sqrt(np.mean(x*x))
rows,points,checks = [],[],[]
for index in range(4):
    vectors = {}
    for box,stem in [(32,'rar_angle_efe_1755896'),(40,'rar_angle_wide_1755905')]:
        folder = base/f'{stem}_{index}'/'products'
        with (folder/'rings.csv').open() as f:
            records = list(csv.DictReader(f))
        gal,gas = ['DDO133','DDO168'][index//2],['natural','robust'][index%2]
        assert all((d['galaxy'],d['gas'],int(d['box']))==(gal,gas,box) for d in records)
        def get(tag,direction,field='turn'):
            return np.array([float(d[field]) for d in records if d['tag']==tag and d['axis']==direction])
        r = get('none','zero','r')
        assert len(r)==(10 if index<2 else 3)
        zero = get('none','zero')
        if box==32:
            ref = r
        np.testing.assert_array_equal(r,ref)
        for tag in ('low','high'):
            for axis in 'xyz':
                for s in 'pm':
                    np.testing.assert_array_equal(get(tag,s+axis,'r'),r)
                a,b = (get(tag,s+axis) for s in 'pm')
                even,odd = (a+b)/2,(a-b)/2
                extra = even-zero
                np.testing.assert_allclose(rms(odd)**2+rms(even)**2,(rms(a)**2+rms(b)**2)/2,rtol=1e-12)
                if axis=='z':
                    assert rms(odd)<1e-12
                dv = max(abs(get(tag,s+axis,'dv')).max() for s in 'pm')
                key = dict(galaxy=gal,gas=gas,tag=tag,axis=axis)
                rows.append(dict(**key,box=box,zero=rms(zero),plus=rms(a),minus=rms(b),
                                 even=rms(even),odd=rms(odd),even_minus_zero=rms(extra),
                                 odd_fraction=rms(odd)**2/(rms(odd)**2+rms(extra)**2),
                                 even_ratio=rms(even)/rms(zero),peak_kms=dv))
                for j,rad in enumerate(r):
                    points.append(dict(**key,box=box,r=rad,plus=a[j],minus=b[j],
                                       baseline=zero[j],even=even[j],odd=odd[j]))
                if box==32:
                    vectors[tag,axis]=(a,b,odd,extra)
                else:
                    delta = np.array([a,b,odd,extra])-vectors[tag,axis]
                    checks.append(dict(**key,plus_change=rms(delta[0]),minus_change=rms(delta[1]),
                                       odd_change=rms(delta[2]),extra_change=rms(delta[3]),
                                       odd_wide=rms(odd),extra_wide=rms(extra)))
assert len(rows)==48 and len(checks)==24
write_table(out/'parity.csv',rows)
write_table(out/'volume.csv',checks)
write_table(out/'profiles.csv',points)
plt.rcParams.update({'font.size':10})
fig,axes = plt.subplots(1,2,figsize=(8,3.8),gridspec_kw={'wspace':0})
for ax,gal in zip(axes,['DDO133','DDO168']):
    ax.axhline(0,color='0.75',lw=.8)
    ax.text(.04,.94,gal.replace('DDO','DDO '),transform=ax.transAxes,va='top')
    for gas,ls in [('natural','-'),('robust','--')]:
        sel = [p for p in points if p['galaxy']==gal and p['gas']==gas and p['axis']=='x'
               and p['tag']=='high' and p['box']==40]
        for field,color,label in [('plus','#b64e22','+x'),('minus','#216699','−x'),
                                  ('even','#08785e','Even'),('baseline','#343139','Zero field')]:
            ax.plot([p['r'] for p in sel],[1e3*p[field] for p in sel],ls,
                    lw=1.5,color=color,label=label if gas=='natural' else None)
    ax.set_xlabel('Radius (kpc)')
    ax.set_xlim(.95,3.04)
    ax.set_xticks([1.25,1.75,2.25,2.75])
    ax.tick_params(direction='in',top=True,right=True)
ylim = 1.35*max(abs(x) for ax in axes for line in ax.lines for x in line.get_ydata())
for ax in axes:
    ax.set_ylim(-ylim,ylim)
axes[1].tick_params(labelleft=False)
axes[1].legend(loc='lower center',ncol=2,frameon=False)
axes[0].set_ylabel('Gas turn response ($10^{-3}$ dex)')
fig.subplots_adjust(left=.11,right=.98,bottom=.16,top=.98)
for ext in ('pdf','png'):
    fig.savefig(out/('field_reversal.'+ext),dpi=160)
