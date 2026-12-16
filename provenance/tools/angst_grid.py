"""Check ring mean and angular stability for paired gravity predictions."""
from pathlib import Path
import sys
import numpy as np
from vla_angst_metadata import read_csv,write_csv

data = []
for mode,path in zip(('base','wide','fine'),map(Path,sys.argv[1:]),strict=True):
    with np.load(path/'rays.npz') as bank:
        np.testing.assert_array_equal(bank['radii'],[40,72,104])
        np.testing.assert_allclose(bank['phi'],np.deg2rad(np.arange(360)))
        rows = read_csv(path/'fields.csv')
        assert len(rows)==(24 if mode=='base' else 12)
        tab = {}
        for row in rows:
            assert row['mesh']==mode
            name,ml,sky,rad = (row[k] for k in ('name','ml','sky','arcsec'))
            j = [40,72,104].index(int(rad))
            b,q,n = bank[f'{name}_{ml}_{sky}'][:,j]
            np.testing.assert_allclose(n-b,(n-b).mean())
            v = np.sqrt(np.mean([b,q,n],axis=1)*float(row['kpc'])*3085.677581491367)
            np.testing.assert_allclose(v,[float(row[k]) for k in ('vbar','vq','vnfw')])
            tab[name,ml,sky,rad] = (v[1]-v[2],q-n,row)
        data.append(tab)
summary = []
for key in sorted(data[2]):
    name,ml,sky,rad = key
    (b,u,ref),(w,v,rw),(f,z,rf) = [t[key] for t in data]
    for k in ('stars','gas','m200','c200','kpc'):
        assert ref[k]==rw[k]==rf[k]
    sky_dv = max(abs(data[0][name,'0.5',s,rad][0]-b) for s in ('-1','1')) if ml=='0.5' else ''
    summary.append(dict(name=name,ml=ml,radius=rad,fine_dv=f,box=w-b,mesh=f-b,
                        sky=sky_dv,same_sign=int(b*w>0 and b*f>0),
                        angular_box_rms=np.std(v-u),angular_mesh_rms=np.std(z-u),
                        angular_signal_rms=np.std(z)))
assert len(summary)==12
write_csv(Path('comparison.csv'),summary)
