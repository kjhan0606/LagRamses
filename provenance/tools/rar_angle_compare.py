"""Measure relative orientation changes across meshes, maps and force prescriptions."""
import csv
import sys
from pathlib import Path
import numpy as np
from ngc2403_external_halo import write_table

src,out = map(Path,sys.argv[1:])
out.mkdir()
def read(folder,file):
    with (src/folder/'products'/file).open() as f:
        return list(csv.DictReader(f))
data = [read('rar_relative_angle_1755807','rings.csv'),
        read('rar_angle_fine_1755810','rings.csv'),
        read('rar_angle_local_1755861','local.csv')]
def rms(x):
    return np.sqrt(np.mean(x**2))
rows = []
rings = []
for gal in ('DDO133','DDO168'):
    for name in ('natural','robust'):
        def extract(table,key):
            matches = [d for d in table if d['galaxy']==gal and d['gas']==name and
                       d.get('stars_turns','0')=='0' and d.get('gas_turns','1')=='1']
            return np.array([float(d[key]) for d in matches])
        r = extract(data[0],'r')
        assert len(r)==(10 if gal=='DDO133' else 3) and np.all(np.diff(r)>0)
        for t in data[1:]:
            np.testing.assert_array_equal(extract(t,'r'),r)
        coarse,fine = [extract(t,'delta_dex') for t in data[:2]]
        local = extract(data[2],'local_dex')
        v = extract(data[1],'dv_kms')
        for t in data[:2]:
            np.testing.assert_allclose(extract(t,'g0'),extract(t,'g'),atol=1e-24,rtol=1e-10)
            np.testing.assert_allclose(extract(t,'delta_dex'),np.log10(extract(t,'q')/extract(t,'q0')))
        # Remove a free offset and a linear trend in physical radius.
        X = np.column_stack([np.ones(len(r)),r])
        residual = fine-X@np.linalg.lstsq(X,fine,rcond=None)[0]
        np.testing.assert_allclose(X.T@residual,0,atol=1e-12)
        def bend(y):
            if gal=='DDO168':
                return y[1]-np.interp(r[1],r[[0,2]],y[[0,2]])
            return ''
        rows.append(dict(galaxy=gal,gas=name,coarse_rms=rms(coarse),fine_rms=rms(fine),
                         mesh_change_rms=rms(coarse-fine),fine_mean=fine.mean(),
                         fine_residual_rms=rms(residual),fine_peak_kms=max(abs(v)),
                         local_rms=rms(local),local_vs_coarse_rms=rms(local-coarse),
                         coarse_bend=bend(coarse),fine_bend=bend(fine),local_bend=bend(local)))
        for j in range(len(r)):
            rings.append(dict(galaxy=gal,gas=name,r=r[j],q256=coarse[j],q512=fine[j],
                              local256=local[j],detrended512=residual[j],dv512=v[j]))
write_table(out/'comparison.csv',rows)
write_table(out/'ring_changes.csv',rings)
