"""Reversal of the environment around each unmodified input density."""
import sys
import numpy as np
from pathlib import Path
from rar_relative_angle import read, write_table, M_PER_KPC

src,out = map(Path,sys.argv[1:])
out.mkdir()
def rms(x):
    return np.sqrt(np.mean(x*x))
rows,checks = [],[]
for i in range(4):
    previous = {}
    for box,folder in [(32,'rar_angle_efe_1755896'),(40,'rar_angle_wide_1755905')]:
        data = read(src/f'{folder}_{i}/products/rings.csv')
        gal,name = data[0]['galaxy'],data[0]['gas']
        def arr(tag,label,k):
            return np.array([float(d[k]) for d in data if d['tag']==tag and d['axis']==label])
        r = arr('none','zero','r')
        q0 = arr('none','zero','q')
        for tag in ('low','high'):
            for axis in 'xyz':
                gp,gm = [arr(tag,s+axis,'q') for s in 'pm']
                for s in 'pm':
                    np.testing.assert_array_equal(arr(tag,s+axis,'r'),r)
                odd = .5*np.log10(gp/gm)
                if axis=='z':
                    assert max(abs(odd))<1.e-11
                even = .5*np.log10(gp*gm/q0**2)
                dv = np.sqrt(r*M_PER_KPC)/1000*(np.sqrt(gp)-np.sqrt(gm))
                bend = 2*(odd[1]-np.interp(r[1],r[[0,2]],odd[[0,2]])) if gal=='DDO168' else ''
                key = dict(galaxy=gal,gas=name,tag=tag,axis=axis)
                rows.append(dict(**key,box=box,odd=rms(odd),even=rms(even),peak_difference_kms=max(abs(dv)),
                                 bend_difference_dex=bend))
                if box==32:
                    previous[tag,axis] = odd,even
                else:
                    u,v = previous[tag,axis]
                    checks.append(dict(**key,odd_change=rms(odd-u),even_change=rms(even-v)))
assert len(rows)==48
write_table(out/'native.csv',rows)
write_table(out/'box.csv',checks)
