"""Apply the DDO 52 nine-point halo sensitivity grid to the fine fields."""
from pathlib import Path
from itertools import product
import numpy as np
from ngc2403_external_halo import halo_parameters,dm_v2
from vla_angst_metadata import read_csv,write_csv

rows = read_csv(Path('provenance/results/angst_field_1763987/fields.csv'))
results,summary = [],[]
for name,ml in product(('DDO99','DDO190'),('0.5','0.7')):
    group = [r for r in rows if r['name']==name and r['ml']==ml]
    assert [r['arcsec'] for r in group]==['40','72','104']
    def col(k):
        return np.array([float(r[k]) for r in group])
    assert np.ptp(col('stars'))==0
    cases = []
    for ds,dc in product((-.15,0,.15),(-.11,0,.11)):
        m,r,c = halo_parameters(col('stars')[0],ds,dc)
        pred = np.sqrt(col('vbar')**2+dm_v2(col('kpc'),m,r,c))
        diff = col('vq')-pred
        if ds==dc==0:
            np.testing.assert_allclose(diff,col('dv'),atol=1e-10)
        cases.append(diff)
        results.append(dict(name=name,ml=ml,ds=ds,dc=dc,m200=m,c200=c,
                            d40=diff[0],d72=diff[1],d104=diff[2],
                            rms=np.sqrt(np.mean(diff**2)),max_abs=max(abs(diff))))
    arr = np.array(cases)
    summary.append(dict(name=name,ml=ml,negative=int(np.sum((arr<0).all(axis=1))),
                        positive=int(np.sum((arr>0).all(axis=1))),
                        min_max_abs=np.abs(arr).max(axis=1).min(),
                        d40_min=min(arr[:,0]),d40_max=max(arr[:,0]),
                        d72_min=min(arr[:,1]),d72_max=max(arr[:,1]),
                        d104_min=min(arr[:,2]),d104_max=max(arr[:,2])))
write_csv(Path('halos.csv'),results)
write_csv(Path('summary.csv'),summary)
