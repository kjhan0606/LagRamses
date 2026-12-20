"""Verify the L14 restart segment and the synchronized output before its last step."""
import json
from pathlib import Path
import re
import sys
import h5py
import numpy as np
from peak_dual_series import check_dump, records

log = Path('rank_0.log').read_text()
assert 'Run completed' in log and 'FFTW3 CPU direct Poisson solver enabled' in log
assert 'HDF5: streaming restore with saved Hilbert ownership' in log
for label in ('AMR','hydro','poisson'):
    assert f'HDF5 {label} restore done.' in log
log = re.sub(r'RAR_GLOBAL_INVENTORY_V([12])\s*',r'RAR_GLOBAL_INVENTORY_V\1',log)
leg = sys.argv[1:2]==["z49-leg"]
if leg:
    from peak_z49_leg import schedule, check_clock
    site,origin,endpoint = sys.argv[2:]
    assert site in ("l_PP","q_PP")
assert leg or sys.argv[1:] in ([], ['continue'], ['--native-cloud'], ['continue','--native-cloud'],
                       ['z49'], ['z49','--native-cloud'], ['continue','--newtonian'], ['--native-p3'], ['continue','--native-p3'])
newton = '--newtonian' in sys.argv[1:]
z49 = leg or 'z49' in sys.argv[1:]
continuation = z49 or 'continue' in sys.argv[1:]
deep = '--native-p3' in sys.argv[1:]
native = (leg and site=="q_PP") or deep or '--native-cloud' in sys.argv[1:]
birth = 22 if deep else 14
width = 2.**(1-birth)
if deep:
    assert 'STELLAR_SOURCE_RESTART_IDENTITY_PASS' in log
    assert re.search(r'RAR_EARLY_GAS_REFINE up to level\s+22\b',log)
mode = 127 if native else 63
if leg:
    start,stop,number = schedule(site,int(origin),int(endpoint))
elif z49:
    start,stop,number = 320,621,4
elif continuation:
    start,stop,number = 160,320,2 if newton else 3
else:
    start,stop,number = 8,160,2
if native:
    assert 'RAR_QUMOND_LEGACY_EMPTY_V1' not in log
    widths=re.findall(r'RAR_QUMOND_CLOUD_V1 CUBE_TOPHAT COMOVING_CODE\s+(\S+)\s+(\S+)',log)
    np.testing.assert_array_equal(np.asarray(widths,float), [[width,width]])
    for num,expected in ((number-1,start),(number,stop)):
        with h5py.File(f'output_{num:05d}/data_{num:05d}.h5') as f:
            h=f['header'].attrs
            assert h['qumond_source_mode'].item()==mode
            assert h['qumond_birth_level'].item()==birth
            if deep:
                assert h['rar_early_gas_level'].item()==h['nlevelmax'].item()==birth
                assert h['rar_early_gas_cut'].item()==.5
                assert h['qumond_force_enabled'].item()==1 and h['qumond_initial_particle_level'].item()==14
                assert h['ncpu'].item()==16 and h['qumond_previous_step'].item()==expected-1
                assert h['qumond_sync_schema'].item()==2
            assert h['nstep_coarse'].item()==h['qumond_source_generation'].item()==expected
            assert h['qumond_cloud_boxlen'].item()==1.
            for name in ('schema','units','kernel'):
                assert h['qumond_cloud_'+name].item()==1
            for name in ('particle','sink'):
                assert h[f'qumond_{name}_cloud_width'].item()==width
if continuation:
    parent = json.loads(Path('parent.json').read_text())
    assert parent['checkpoint_step'] == start
    if newton:
        # The Newtonian parent evolved continuously from z=99. It
        # saved its first dump at 160 and one overlapping interval.
        assert parent['steps']==161 and len(parent['aexp'])==161
        parent['epochs']=parent['aexp']
        parent['aexp']=parent['epochs'][-2]
        parent['gas_mass']=parent['gas_mass'][-2]
        np.testing.assert_allclose(parent['aexp'],.011699877790578905,rtol=1e-11,atol=0)
        for num, step in ((1,start),(2,stop)):
            with h5py.File(f'output_{num:05d}/data_{num:05d}.h5') as f:
                h=f['header'].attrs
                assert h['ncpu'].item()==16 and h['qumond_force_enabled'].item()==0
                assert h['qumond_sync_schema'].item()==2 and h['qumond_previous_step'].item()==step-1
                assert h['nstep_coarse'].item()==h['qumond_source_generation'].item()==step
                assert h['qumond_source_mode'].item()==63 and h['qumond_birth_level'].item()==14
    with h5py.File(f'output_{number-1:05d}/data_{number-1:05d}.h5') as f:
        attrs = f['header'].attrs
        assert attrs['nstep_coarse'].item() == attrs['qumond_source_generation'].item() == start
        assert attrs['qumond_source_mode'].item() == mode
        np.testing.assert_allclose(attrs['aexp'].item(), parent['aexp'], atol=0, rtol=1e-12)
        clock = [start, attrs['time'].item(), attrs['qumond_proper_time'].item()]
    prior = Path('parent.log').read_text()
    previous = records(prior,'RAR_QUMOND_EVOLVE_END_V1',5)[-1]
    assert previous[0] == start
    np.testing.assert_allclose(clock[1], previous[1], rtol=0, atol=1e-11)
    resume = dict(end=[previous], restart_clock=[clock], force_rms=parent['rms_force'][-2:])
else:
    resume = json.loads(Path('resume.json').read_text())
    if native:
        assert resume['source_mode']==mode
steps = np.arange(start,stop+1)
end = records(log,'RAR_QUMOND_EVOLVE_END_V1',5)
np.testing.assert_array_equal(end[:,0],steps)
np.testing.assert_allclose(end[:1],resume['end'],atol=1e-12,rtol=1e-10)
np.testing.assert_allclose(records(log,'RAR_QUMOND_RESTART_CLOCK_V1',3),resume['restart_clock'],atol=1e-12,rtol=1e-12)
np.testing.assert_allclose(end[:,2]-end[:,1],end[:,3],atol=1e-11,rtol=0)
np.testing.assert_allclose(end[1:,1],end[:-1,2],atol=1e-11,rtol=0)
assert np.isfinite(end).all() and np.all((end[:,3]>0)&(end[:,3]<=.0425+1e-14))
pub = records(log,'RAR_QUMOND_PUBLICATION_V1',10)
if newton:
    assert re.search(r'RAR_COMPOSITE_MODEL_V1\s+F\s+0\b',log)
    assert np.all(pub[:,4]==0)
    np.testing.assert_allclose(end[:,3],.0425,rtol=0,atol=1e-12)
assert np.isfinite(pub).all() and (pub[:,9]>0).all()
assert abs(pub[:,5:7]).max()<=1e-9 and abs(pub[:,7]).max()<=1e-12
last = pub[np.r_[np.diff(pub[:,0])!=0,True]]
np.testing.assert_array_equal(last[:,0],steps)
np.testing.assert_allclose(last[:,1],end[:,2],atol=1e-11,rtol=0)
np.testing.assert_allclose([pub[0,9],last[0,9]],resume['force_rms'],rtol=1e-7,atol=0)
guess = records(log,'RAR_QUMOND_SECANT_GUESS_V1',4)
assert np.isfinite(guess).all() and np.any(guess[:,2:]>0)
base = json.loads(Path('series.json').read_text())
if newton:
    gas,mask,tag=base['gas_mass'],base['mask_mass'],base['level_tag_mass']
else:
    gas,mask,tag=base['gas_mass'][7],base['mask_mass'][7],None
for label in ('before_native_return','after_native_return','before_native_seed','after_native_seed',
              'before_native_birth','after_native_birth'):
    inv = records(log,'RAR_GLOBAL_INVENTORY_V1'+label,34)
    np.testing.assert_array_equal(inv[:,0],steps)
    assert np.isfinite(inv).all() and (inv[:,2]==19).all() and not inv[:,23:].any()
    assert (np.diff(inv[:,1])>0).all() and (inv[:,7]>0).all()
    for col,ref in [(3,gas),(21,mask),(20,inv[0,20] if tag is None else tag)]:
        np.testing.assert_allclose(inv[:,col],ref,rtol=1e-5 if col==21 else 1e-8,atol=0)
for tag in ('before_cooling','after_cooling'):
    heat = records(log,'RAR_GLOBAL_INVENTORY_V2'+tag,36)
    assert np.isfinite(heat).all() and (heat[:,4]==19).all()
    for i in steps:
        np.testing.assert_array_equal(np.sort(heat[heat[:,0]==i,3]),np.arange(8,birth+1))
    if deep and tag=='before_cooling':
        before=heat
if deep:
    np.testing.assert_array_equal(before[:,:5],heat[:,:5])
    idle=heat[:,3]>14
    np.testing.assert_allclose(before[idle,5:],heat[idle,5:],rtol=1e-12,atol=0)
    np.testing.assert_array_equal(inv[:,22],parent['checkpoint']['leaves'] if continuation else resume['leaves'])
    np.testing.assert_allclose(inv[-2,1],.01387312356273937 if continuation else .011699877790578905,rtol=1e-11,atol=0)
    np.testing.assert_allclose(end[:,3],.0425,atol=1e-12,rtol=0)
if continuation:
    np.testing.assert_allclose(inv[0,1],parent['epochs'][-1],rtol=1e-12,atol=0)
    assert inv[-2,1] > parent['aexp']
    np.testing.assert_allclose(inv[0,3],parent['gas_mass'],rtol=1e-8,atol=0)
    if native or z49 or newton:
        # The first restored interval overlaps the last interval of the parent.
        old = re.sub(r'RAR_GLOBAL_INVENTORY_V([12])\s*',r'RAR_GLOBAL_INVENTORY_V\1',prior)
        old_inv = records(old,'RAR_GLOBAL_INVENTORY_V1after_native_birth',34)[-1]
        assert old_inv[0] == inv[0,0] == start
        np.testing.assert_array_equal(old_inv[22:],inv[0,22:])
        np.testing.assert_allclose(old_inv[[3,7,20,21]],inv[0,[3,7,20,21]],rtol=1e-8,atol=0)
        clock_table=json.loads(Path('clock.json').read_text())['scale_factors'] if z49 else None
        expected=float(clock_table[str(stop)]) if z49 else .01387312356273937
        if leg:
            check_clock(start,stop,inv[:,1],dict(scale_factors=clock_table))
        elif z49:
            for k in (480,619,620,621):
                np.testing.assert_allclose(inv[k-start-1,1],clock_table[str(k)],rtol=1.e-11,atol=0)
            assert inv[-3,1] < .02 <= inv[-2,1]
        np.testing.assert_allclose(inv[-2,1],expected,rtol=1.e-11,atol=0)
dump = check_dump(Path(f'output_{number:05d}/data_{number:05d}.h5'),inv[-2,[3,7,20,21]],inv[-2,1],inv[-2,22],step=stop,source_mode=mode,birth_level=birth)
np.testing.assert_allclose(dump['rms'],last[-2,9],atol=0,rtol=1e-7)
times = np.array(re.findall(r'Time elapsed since last coarse step:\s*([.0-9]+) s',log),float)
assert len(times)==len(steps) and (times>0).all()
print(json.dumps(dict(checkpoint=dump,checkpoint_step=stop,aexp=inv[-2,1],time=end[-2,2],
    gas_mass=inv[-2,3],mask_mass=inv[-2,21],min_dt=end[:,3].min(),max_residual=abs(pub[:,5:7]).max(),
    median_seconds=np.median(times[1:-1]),step_seconds=times.tolist(),epochs=inv[:,1].tolist(),
    rms_force=last[:,9].tolist(),iterations=pub[:,3:5].tolist()),indent=2,allow_nan=False))
