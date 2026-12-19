"""Audit both branches of the compact L13 zoom."""
from pathlib import Path
import json
import re
import sys
import numpy as np
from check_qumond_cosmo_step import records
from peak_dual_series import check_dump

log = Path('rank_0.log').read_text()
assert 'Run completed' in log and 'RAR_QUMOND_FRESH_V1' in log
assert log.count('IC/namelist omega_b consistent:') >= 6
assert re.search(r'RAR_BIRTH_MASK slot=19 min_level=\s*13\s+cut=\s*0\.500', log)
for level in range(8, 14):
    for field in (13, 14):
        assert f'Reading file ic{level}/ic_pvar_000{field}' in log
log = re.sub(r'RAR_GLOBAL_INVENTORY_V([12])\s*', r'RAR_GLOBAL_INVENTORY_V\1', log)
count=int(sys.argv[2]) if len(sys.argv)>2 else 9
assert count in (9,17,161)
stride = 2 if count == 17 else 1
steps = np.arange(count)
end = records(log, 'RAR_QUMOND_EVOLVE_END_V1', 5)
np.testing.assert_array_equal(end[:, 0], steps)
np.testing.assert_allclose(end[:, 3], .0425/stride, atol=1e-12, rtol=0)
np.testing.assert_allclose(end[:, 2]-end[:, 1], end[:, 3], atol=1e-11, rtol=0)
np.testing.assert_allclose(end[1:, 1], end[:-1, 2], atol=1e-11, rtol=0)
pub = records(log, 'RAR_QUMOND_PUBLICATION_V1', 10)
assert np.isfinite(pub).all() and len(pub) >= 19 and np.all(pub[:, 9]>0)
assert np.max(abs(pub[:, 5:7])) <= 1e-9 and np.max(abs(pub[:, 7])) <= 1e-12
model=sys.argv[1]
assert model in ('q','n')
assert bool(np.any(pub[:,4]!=0))==(model=='q')
last = pub[np.r_[np.diff(pub[:, 0]) != 0, True]]
np.testing.assert_array_equal(last[:, 0], steps)
np.testing.assert_allclose(last[:, 1], end[:, 2], rtol=0, atol=1e-11)
old = json.loads(Path('baseline.json').read_text())
reference = json.loads(Path('reference.json').read_text())
assert old['model']==model and pub[0,2]==old['leaves']
np.testing.assert_allclose(pub[0,9],old['rms_force'][0],rtol=5e-8,atol=0)
if stride == 1:
    np.testing.assert_allclose(last[0,9],old['rms_force'][-1],rtol=5e-8,atol=0)
else:
    assert 'FFTW3 CPU direct Poisson solver enabled' in log
    assert np.all(np.diff(end[:,2])>0)
for label in ('before_native_return','after_native_return','before_native_seed','after_native_seed',
              'before_native_birth','after_native_birth'):
    inv = records(log, 'RAR_GLOBAL_INVENTORY_V1'+label, 34)
    np.testing.assert_array_equal(inv[:, 0], steps)
    assert np.isfinite(inv).all() and np.all(inv[:, 2] == 19) and not inv[:, 23:].any()
    assert np.all(inv[:, 7] > 0)
    np.testing.assert_allclose(inv[:, 3], old['gas_mass'], rtol=1e-8)
    np.testing.assert_allclose(inv[:, 20], old['level_tag_mass'], rtol=1e-8, atol=0)
    np.testing.assert_allclose(inv[:, 21], old['mask_mass'], rtol=1e-5, atol=0)
heat = records(log, 'RAR_GLOBAL_INVENTORY_V2after_cooling', 36)
assert np.isfinite(heat).all() and np.all(heat[:, 4] == 19)
for step in steps:
    np.testing.assert_array_equal(np.sort(heat[heat[:, 0] == step, 3]), np.arange(8, 14))
matched = inv[stride-1:9*stride:stride, 1]
np.testing.assert_allclose(matched, reference['aexp'][:len(matched)], rtol=0, atol=1e-11)
assert len(matched) == (8 if count==17 else 9)
if count==161:
    prefix=json.loads(Path('prefix.json').read_text())
    assert prefix['model']==model and prefix['steps']==9
    np.testing.assert_allclose(last[:9,9],prefix['rms_force'],atol=0,rtol=1e-7)
    np.testing.assert_allclose(inv[:9,3],prefix['gas_mass'],atol=0,rtol=1e-10)
    assert np.all(np.diff(inv[:,1])>0)
    assert 'FFTW3 CPU direct Poisson solver enabled' in log
dump = check_dump(Path('output_00001/data_00001.h5'), inv[-2, [3, 7, 20, 21]], inv[-2, 1], inv[-2, 22],step=count-1,finest=13)
np.testing.assert_allclose(dump['rms'], last[-2, 9], atol=0, rtol=1e-7)
print(json.dumps({'steps':count,'checkpoint_step':count-1,'aexp':inv[:,1].tolist(),
  'gas_mass':inv[:,3].tolist(),'leaves':inv[:,22].tolist(),'rms_force':last[:,9].tolist(),
  'q_reference_checkpoint_rms_force':reference['checkpoint']['rms'] if count==9 else None,
  'model':model,'checkpoint':dump,'max_residual':np.max(abs(pub[:,5:7])),'iterations':pub[:,3:5].tolist()},indent=2,allow_nan=False))
