"""Compare gas-only and joint turns at fixed external field using disc symmetry."""
import numpy as np
import sys
from pathlib import Path
from rar_relative_angle import (sources, read, volume, sample, discrete_reference,
                                A0_CGS, UNITS_TIME_S, KPC_CM, write_table)

src,light,out,base = map(Path,sys.argv[1:])
out.mkdir()
rows,details = [],[]
def rms(x):
    return np.sqrt(np.mean(x*x))
for i,(gal,name,r,stars,gas,ref) in enumerate(sources(src,light,256)):
    table = read(base/f'rar_angle_efe_1755896_{i}/products/rings.csv')
    r = r[r>=1]
    def values(tag,axis,key):
        d = [item for item in table if item['tag']==tag and item['axis']==axis]
        np.testing.assert_array_equal([float(t['r']) for t in d],r)
        return np.array([float(t[key]) for t in d])
    # Arrays have order y,x. np.rot90 maps (x,y) to (y,-x).
    inverse = dict(px='py',py='mx',mx='my',my='px',pz='pz',mz='mz')
    length = 32*KPC_CM
    a0 = A0_CGS*UNITS_TIME_S**2/length
    density = volume(np.rot90(stars),np.rot90(gas),32,256)
    g,q = discrete_reference(density,1/256,a0,np.array([10**-2.194*a0,0.,0.]))
    measured = sample(q,r,dict(unit_length_cm=length))[0][0].mean(axis=1)
    replay = values('high','py','q')
    np.testing.assert_allclose(measured,replay,rtol=1e-10,atol=1e-24)
    del density,g,q
    zero = values('none','zero','turn')
    for tag in ('low','high'):
        for axis in 'xyz':
            raw,joint,star = [],[],[]
            for sign in 'pm':
                label = sign+axis
                q00 = values(tag,label,'q')
                q01 = values(tag,label,'q_turn')
                q11 = values(tag,inverse[label],'q')
                raw.append(np.log10(q01/q00))
                joint.append(np.log10(q11/q00))
                star.append(np.log10(q01/q11))
            raw,joint,star = map(np.asarray,(raw,joint,star))
            np.testing.assert_allclose(raw,joint+star,rtol=0,atol=2e-15)
            key = dict(galaxy=gal,gas=name,tag=tag,axis=axis)
            rows.append(dict(**key,replay_max_rel=max(abs(measured/replay-1)),
                             raw_field=rms(raw-zero),joint_field=rms(joint),star_field=rms(star-zero),
                             raw_odd=rms((raw[0]-raw[1])/2),star_odd=rms((star[0]-star[1])/2)))
            for j,rad in enumerate(r):
                for k,sgn in enumerate('pm'):
                    details.append(dict(**key,sign=sgn,r=rad,zero=zero[j],raw=raw[k,j],
                                        joint=joint[k,j],star=star[k,j]))
assert len(rows)==24
write_table(out/'decomposition.csv',rows)
write_table(out/'rings.csv',details)
