"""Compare opposite fields and gas turns at fixed physical radii and volume."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from rar_relative_angle import read, write_table, M_PER_KPC

base,out = map(Path,sys.argv[1:])
out.mkdir()
rows,profiles = [],[]
fig,panels = plt.subplots(1,2,figsize=(10,4),layout='constrained')

def rms(v):
    return np.sqrt(np.mean(v*v))

def pair(table,tag,axis,key):
    return np.array([[float(d[key]) for d in table if d['tag']==tag and d['axis']==s+axis]
                     for s in 'pm'])

for i in range(4):
    tables = [read(base/f'{folder}_{i}/products/rings.csv')
              for folder in ('rar_angle_efe_1755896','rar_efe_fine_1755982')]
    gal,name = (tables[0][0][k] for k in ('galaxy','gas'))
    r = np.array([float(d['r']) for d in tables[0] if d['tag']=='none'])
    assert len(r)==(10 if gal=='DDO133' else 3)
    for n,table in zip((256,512),tables):
        assert len(table)==13*len(r)
        assert all((d['galaxy'],d['gas'],int(d['box']),int(d.get('cells',256)))==
                   (gal,name,32,n) for d in table)
        np.testing.assert_array_equal([float(d['r']) for d in table if d['tag']=='none'],r)
    for tag in ('low','high'):
        for axis in 'xyz':
            key = dict(galaxy=gal,gas=name,tag=tag,axis=axis)
            for t in tables:
                np.testing.assert_array_equal(pair(t,tag,axis,'r'),[r,r])
            q = np.array([pair(t,tag,axis,'q') for t in tables])
            turn = np.array([pair(t,tag,axis,'turn') for t in tables])
            assert np.isfinite(q).all() and q.min()>0 and np.isfinite(turn).all()
            odd = .5*np.log10(q[:,0]/q[:,1])
            speed = np.sqrt(q*r*M_PER_KPC)/1000
            dv = speed[:,0]-speed[:,1]
            if axis=='z':
                np.testing.assert_allclose(dv,0,atol=1e-9)
            flip = (turn[:,0]*turn[:,1]<0)&(np.min(abs(turn),axis=1)>1e-12)
            bend = ['','']
            if len(r)==3:
                bend = [2*(a[1]-np.interp(r[1],r[::2],a[::2])) for a in odd]
            rows.append(dict(**key,n=len(r),peak256=max(abs(dv[0])),peak512=max(abs(dv[1])),
                             max_change=max(abs(dv[1]-dv[0])),rms_change=rms(dv[1]-dv[0]),
                             odd256=rms(odd[0]),odd512=rms(odd[1]),bend256=bend[0],bend512=bend[1],
                             flips256=flip[0].sum(),flips512=flip[1].sum(),
                             changed_class=(flip[0]!=flip[1]).sum()))
            for j,rad in enumerate(r):
                profiles.append(dict(**key,r=rad,dv256=dv[0,j],dv512=dv[1,j],
                                     flip256=int(flip[0,j]),flip512=int(flip[1,j])))
            if tag=='high' and axis==('y' if i<2 else 'x'):
                ax = panels[i//2]
                for k,pc in enumerate((125,62.5)):
                    ax.plot(r,dv[k],color=['#006a88','#be4d12'][i%2],ls=['--','-'][k],
                            marker=['x','o'][k],ms=4,label=f'{name}, {pc} pc')
                ax.set_title(f'{gal}    +{axis} vs. −{axis}')
                ax.set_xlabel('Radius (kpc)')
                ax.axhline(0,color='0.6',lw=.7)
                ax.grid(alpha=.2)
                ax.legend(fontsize=8,ncol=2)
assert len(rows)==24
panels[0].set_ylabel('Equivalent speed difference (km/s)')
fig.suptitle('QUMOND external-field reversal   |   fixed mass maps, high field')
fig.savefig(out/'resolution.png',dpi=150)
write_table(out/'summary.csv',rows)
write_table(out/'rings.csv',profiles)
