"""Verify the first extended L14 restart segment, including its step-160 state."""
import json
from pathlib import Path
import re
import numpy as np
from peak_dual_series import check_dump, records

log = Path('rank_0.log').read_text()
assert 'Run completed' in log and 'FFTW3 CPU direct Poisson solver enabled' in log
assert 'HDF5: streaming restore with saved Hilbert ownership' in log
for label in ('AMR','hydro','poisson'):
    assert f'HDF5 {label} restore done.' in log
log = re.sub(r'RAR_GLOBAL_INVENTORY_V([12])\s*',r'RAR_GLOBAL_INVENTORY_V\1',log)
resume = json.loads(Path('resume.json').read_text())
steps = np.arange(8,161)
end = records(log,'RAR_QUMOND_EVOLVE_END_V1',5)
np.testing.assert_array_equal(end[:,0],steps)
np.testing.assert_allclose(end[:1],resume['end'],atol=1e-12,rtol=1e-10)
np.testing.assert_allclose(records(log,'RAR_QUMOND_RESTART_CLOCK_V1',3),resume['restart_clock'],atol=1e-12,rtol=1e-12)
np.testing.assert_allclose(end[:,2]-end[:,1],end[:,3],atol=1e-11,rtol=0)
np.testing.assert_allclose(end[1:,1],end[:-1,2],atol=1e-11,rtol=0)
assert np.isfinite(end).all() and np.all((end[:,3]>0)&(end[:,3]<=.0425+1e-14))
pub = records(log,'RAR_QUMOND_PUBLICATION_V1',10)
assert np.isfinite(pub).all() and (pub[:,9]>0).all()
assert abs(pub[:,5:7]).max()<=1e-9 and abs(pub[:,7]).max()<=1e-12
last = pub[np.r_[np.diff(pub[:,0])!=0,True]]
np.testing.assert_array_equal(last[:,0],steps)
np.testing.assert_allclose(last[:,1],end[:,2],atol=1e-11,rtol=0)
np.testing.assert_allclose([pub[0,9],last[0,9]],resume['force_rms'],rtol=1e-7,atol=0)
guess = records(log,'RAR_QUMOND_SECANT_GUESS_V1',4)
assert np.isfinite(guess).all() and np.any(guess[:,2:]>0)
base = json.loads(Path('series.json').read_text())
for label in ('before_native_return','after_native_return','before_native_seed','after_native_seed',
              'before_native_birth','after_native_birth'):
    inv = records(log,'RAR_GLOBAL_INVENTORY_V1'+label,34)
    np.testing.assert_array_equal(inv[:,0],steps)
    assert np.isfinite(inv).all() and (inv[:,2]==19).all() and not inv[:,23:].any()
    assert (np.diff(inv[:,1])>0).all() and (inv[:,7]>0).all()
    for col,ref in [(3,base['gas_mass'][7]),(21,base['mask_mass'][7]),(20,inv[0,20])]:
        np.testing.assert_allclose(inv[:,col],ref,rtol=1e-5 if col==21 else 1e-8,atol=0)
for tag in ('before_cooling','after_cooling'):
    heat = records(log,'RAR_GLOBAL_INVENTORY_V2'+tag,36)
    assert np.isfinite(heat).all() and (heat[:,4]==19).all()
    for i in steps:
        np.testing.assert_array_equal(np.sort(heat[heat[:,0]==i,3]),np.arange(8,15))
dump = check_dump(Path('output_00002/data_00002.h5'),inv[-2,[3,7,20,21]],inv[-2,1],inv[-2,22],step=160)
np.testing.assert_allclose(dump['rms'],last[-2,9],atol=0,rtol=1e-7)
times = np.array(re.findall(r'Time elapsed since last coarse step:\s*([.0-9]+) s',log),float)
assert len(times)==len(steps) and (times>0).all()
print(json.dumps(dict(checkpoint=dump,checkpoint_step=160,aexp=inv[-2,1],time=end[-2,2],
    gas_mass=inv[-2,3],mask_mass=inv[-2,21],min_dt=end[:,3].min(),max_residual=abs(pub[:,5:7]).max(),
    median_seconds=np.median(times[1:-1]),step_seconds=times.tolist(),epochs=inv[:,1].tolist(),
    rms_force=last[:,9].tolist(),iterations=pub[:,3:5].tolist()),indent=2,allow_nan=False))
