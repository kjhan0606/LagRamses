"""Check all opposing-ray means and changes in the reference acceleration."""
import csv
from pathlib import Path
import json
import numpy as np

out={}
for g in ('hi_geometry','phangs_geometry','infrared_geometry'):
    root=Path(g)
    data={}
    with open(root/'frames.csv') as f:
        for row in csv.DictReader(f):
            assert row['geometry']==g
            key=(int(row['mesh']),int(float(row['box'])),row['model'],row['frame'],int(float(row['radius'])))
            assert key not in data
            data[key]={k:float(row[k]) for k in list(row)[6:]}
    assert len(data)==120
    summary=out[g]={}
    for n,box in [(384,192),(512,192),(512,256),(768,192),(768,288)]:
        with open(root/f'forces_{n}_{box}.csv') as f:
            ref,=[v for v in csv.DictReader(f) if float(v['stellar_offset'])==float(v['concentration_offset'])==0]
        assert ref['case']=='measured' and ref['geometry']==g
        for model,prefix in [('newton','b'),('qumond','q')]:
            tab=summary[f'{n}_{box}_{model}']={}
            for frame in ('raw','centre','stellar','total'):
                rows=[data[n,box,model,frame,r] for r in (120,152,184)]
                def col(k):
                    v=np.array([row[k] for row in rows])
                    assert np.isfinite(v).all()
                    return v
                mean=col('mean_radial')
                np.testing.assert_allclose(mean,[float(ref[f'{prefix}_{a}_ms2']) for a in (120,152,184)],rtol=1e-10,atol=0)
                tab[frame]=dict(nonpositive=int(col('nonpositive').sum()),
                    min_radial_pms2=float(col('min_radial').min()*1e12),
                    frame_pms2=float(np.hypot(col('ax')[0],col('ay')[0])*1e12),
                    tangent_rms_over_mean=(col('tangent_rms')/mean).tolist(),
                    m2_radial_pms2=(col('full_radial_m2')*1e12).tolist())
                np.testing.assert_allclose(tab[frame]['m2_radial_pms2'],tab['raw']['m2_radial_pms2'],atol=1e-10)
print(json.dumps(out,indent=2,allow_nan=False))
