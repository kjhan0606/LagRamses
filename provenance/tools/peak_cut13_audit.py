"""Check the matched L13 reader and first step before any longer run."""
import json
from pathlib import Path
import re
import sys
import numpy as np
from check_qumond_cosmo_step import records

model=sys.argv[1]
assert model in ('q','n')
log=Path('rank_0.log').read_text()
assert 'Run completed' in log and 'RAR_QUMOND_FRESH_V1' in log
assert re.search(r'RAR_BIRTH_MASK slot=19 min_level=\s*13\s+cut=\s*0\.500',log)
assert log.count('IC/namelist omega_b consistent:')>=6 and 'Reading file ic14/' not in log
for lev in range(8,14):
    for k in (13,14):
        assert f'Reading file ic{lev}/ic_pvar_000{k}' in log
ref=json.loads(Path('reference.json').read_text())
mask=json.loads(Path('masks.json').read_text())['13']
expected=ref['checkpoint']['leaves']-7*mask['marked']
log=re.sub(r'RAR_GLOBAL_INVENTORY_V([12])\s*',r'RAR_GLOBAL_INVENTORY_V\1',log)
end=records(log,'RAR_QUMOND_EVOLVE_END_V1',5)
assert end.shape==(1,5) and end[0,0]==0
np.testing.assert_allclose([end[0,2]-end[0,1],end[0,3]],.0425,atol=1e-11,rtol=0)
pub=records(log,'RAR_QUMOND_PUBLICATION_V1',10)
assert pub.shape==(3,10) and np.isfinite(pub).all() and np.all(pub[:,2]==expected)
assert np.all(pub[:,9]>0) and np.max(abs(pub[:,5:7]))<=1e-9 and np.max(abs(pub[:,7]))<=1e-12
assert pub[0,3]>0 and bool(np.any(pub[:,4]!=0))==(model=='q')
np.testing.assert_allclose(pub[-1,1],end[0,2],atol=1e-11,rtol=0)
rows=[]
for label in ('before_native_return','after_native_return','before_native_seed','after_native_seed',
              'before_native_birth','after_native_birth'):
    v,=records(log,'RAR_GLOBAL_INVENTORY_V1'+label,34)
    assert np.isfinite(v).all() and v[2]==19 and v[22]==expected and not v[23:].any() and v[7]>0
    np.testing.assert_allclose(v[1],ref['aexp'][0],atol=1e-12,rtol=0)
    np.testing.assert_allclose(v[3],ref['gas_mass'][0],rtol=1e-8)
    np.testing.assert_allclose(v[21],mask['mass'],rtol=1e-5,atol=0)
    assert 8/128<=v[20]/v[3]<=13/128
    rows.append(v)
heat=records(log,'RAR_GLOBAL_INVENTORY_V2after_cooling',36)
assert np.isfinite(heat).all() and np.all(heat[:,4]==19)
np.testing.assert_array_equal(np.sort(heat[:,3]),np.arange(8,14))
for k in (20,21):
    np.testing.assert_allclose(np.r_[np.array(rows)[:,k],heat[:,k+2]],v[k],rtol=1e-10,atol=0)
print(json.dumps(dict(model=model,aexp=v[1],leaves=int(v[22]),gas_mass=v[3],energy=v[7],
                      level_tag_mass=v[20],mask_mass=v[21],iterations=pub[:,3:5].tolist(),
                      rms_force=pub[:,9].tolist(),max_residual=np.max(abs(pub[:,5:7]))),indent=2,allow_nan=False))
