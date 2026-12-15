"""Search for one NFW halo matching both DDO 47 H I weightings per source setting."""
from pathlib import Path
import sys
import numpy as np
from rar_relative_angle import read,write_table
from ngc2403_external_halo import halo_parameters,halo_structure,dm_v2,M_PER_KPC

base,out = map(Path,sys.argv[1:])
out.mkdir()
dirs = [base/f'ddo47_outer_1756508_{i}/products' for i in range(6)]
data = [row for d in dirs for row in read(d/'rings.csv')]
meta = [row for d in dirs for row in read(d/'summary.csv')]
dm,dc = np.meshgrid(np.linspace(-.2,.2,81),np.linspace(-.1,.1,81))
dm,dc = dm.ravel(),dc.ravel()
zero, = np.flatnonzero((dc==0)&(dm==0))
rows = []
for inc in (30.,37.4,55.):
    for ml,cells in ((.5,256),(1.,256),(2.,256),(1.,512)):
        def select(table,name):
            return [t for t in table if t['map']==name and float(t['inc'])==inc and
                    float(t['ml'])==ml and int(t['cells'])==cells]
        m0 = halo_parameters(float(select(meta,'NA')[0]['stars']),0.,0.)[0]
        mass = m0*10**dm
        radius,c = halo_structure(mass,dc)
        def values(k):
            return np.array([[float(t[k]) for t in select(data,name)] for name in ('NA','R')])
        r = values('r')
        np.testing.assert_array_equal(r[0],r[1])
        q = values('vq')
        v = np.sqrt(values('bar')*r*M_PER_KPC/1e6+
                    dm_v2(r[0],mass[:,None,None],radius[:,None,None],c[:,None,None]))
        np.testing.assert_allclose(v[zero],values('vhalo'),rtol=1e-12)
        for label,start in [('outer',0),('buffer',2)]:
            residual = (v-q)*np.sin(np.deg2rad(inc))
            dist = np.linalg.norm(residual[:,:,start:],axis=2).max(1)
            j = dist.argmin()
            idx = [start,(start+6)//2,6]
            gap = 2*np.log10(q[:,idx]/v[:,:,idx])@[-.5,1.,-.5]
            rows.append(dict(inc=inc,ml=ml,cells=cells,window=label,fixed=dist[zero],trial=dist[j],
                             dm=dm[j],dc=dc[j],m200=mass[j],c200=c[j],min_gap=gap.min(),
                             max_gap=gap.max(),trial_na=gap[j,0],trial_r=gap[j,1]))
assert len(rows)==24
write_table(out/'summary.csv',rows)
