"""Directional external-field response of fixed and quarter-turned gas maps."""
from pathlib import Path
import sys
import numpy as np
from rar_relative_angle import (root, read, sources, volume, sample, write_table,
                                A0_CGS, KPC_CM, UNITS_TIME_S, M_PER_KPC)
from analyze_qumond_spherical_reference import (discrete_phantom_density,
                                               fourth_order_force, periodic_poisson)

src,light,out = map(Path,sys.argv[1:4])
index,box = map(int,sys.argv[4:6])
out.mkdir()
fine = sys.argv[6:] == ['--fine']
assert not fine or box == 32
cells = 512 if fine else box*8
dx = 1/cells
length = box*KPC_CM
a0 = A0_CGS*UNITS_TIME_S**2/length
galaxy,name,r,stars,gas,ref = list(sources(src,light,512 if fine else 256))[index]
mask = r>=1
r = r[mask]
ref = ref[:,mask]
archive = 'rar_angle_fine_1755810' if fine else 'rar_relative_angle_1755807'
old = [d for d in read(root/archive/'products/rings.csv')
       if d['galaxy']==galaxy and d['gas']==name and d['stars_turns']=='0' and d['gas_turns']=='1']
np.testing.assert_array_equal(r,[float(d['r']) for d in old])
# Chae et al. 2021 Table 3 for DDO 168 only. DDO 133 is a matched stress test.
levels = {'none':0., 'low':10**-3.081, 'high':10**-2.194}
directions = {s+axis: np.eye(3)[i]*sign for i,axis in enumerate('xyz')
              for s,sign in [('p',1),('m',-1)]}
cases = [('none','zero',np.zeros(3))]
for tag in ('low','high'):
    for label,d in directions.items():
        cases.append((tag,label,d*a0*levels[tag]))

def mean(force):
    return sample(force,r,dict(unit_length_cm=length))[0][0].mean(axis=1)

def calculate(turn):
    density = volume(stars,np.rot90(gas,turn),box,cells)
    g = fourth_order_force(periodic_poisson(density,dx),dx)
    gn = mean(g)
    if box==32:
        np.testing.assert_allclose(gn,ref[0],rtol=2e-10,atol=1e-24)
    result = {}
    for tag,label,ext in cases:
        print(galaxy,name,turn,tag,label,flush=True)
        pd = discrete_phantom_density(g,dx,a0,ext)
        assert abs(pd.sum())<1.e-11*np.abs(pd).sum()
        values = mean(fourth_order_force(periodic_poisson(density+pd,dx),dx))
        assert np.isfinite(values).all() and values.min()>0
        result[tag,label] = values
        del pd
    if box==32:
        baseline = ref[1] if not turn else [float(d['q']) for d in old]
        np.testing.assert_allclose(result['none','zero'],baseline,rtol=2e-10,atol=1e-24)
    for tag in ('low','high'):
        np.testing.assert_allclose(result[tag,'pz'],result[tag,'mz'],rtol=1.e-10,atol=1.e-24)
    return gn,result

g,base = calculate(0)
gt,turned = calculate(1)
np.testing.assert_allclose(g,gt,rtol=2e-10,atol=1e-24)
zero = ('none','zero')
delta0 = np.log10(turned[zero]/base[zero])
def rms(x):
    return np.sqrt(np.mean(x*x))
def bend(x):
    if galaxy=='DDO168':
        return x[1]-np.interp(r[1],r[[0,2]],x[[0,2]])
    return ''
records,summary = [],[]
for tag,label,_ in cases:
    a,b = base[tag,label],turned[tag,label]
    env = np.log10(a/base[zero])
    effect = np.log10(b/a)
    cross = effect-delta0
    np.testing.assert_allclose(cross,np.log10(b/turned[zero])-env,atol=1.e-14,rtol=0)
    dv = np.sqrt(r*M_PER_KPC)/1000*(np.sqrt(b)-np.sqrt(a))
    key = dict(galaxy=galaxy,gas=name,box=box,cells=cells,tag=tag,axis=label,eN=levels[tag])
    summary.append(dict(**key,env_rms=rms(env),turn_rms=rms(effect),ratio=rms(effect)/rms(delta0),
                        cross_rms=rms(cross),peak_kms=max(abs(dv)),turn_bend=bend(effect),
                        env_bend=bend(env),cross_bend=bend(cross)))
    for j,rad in enumerate(r):
        records.append(dict(**key,r=rad,g=g[j],q=a[j],q_turn=b[j],env=env[j],
                            turn=effect[j],cross=cross[j],dv=dv[j]))
assert len(summary)==13
write_table(out/'rings.csv',records)
write_table(out/'summary.csv',summary)
