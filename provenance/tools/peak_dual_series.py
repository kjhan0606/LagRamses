"""Check a nine-step QUMOND zoom, with one synchronized dump at step eight."""
from pathlib import Path
import json
import re
import h5py
import numpy as np
from check_qumond_cosmo_step import records

def read(name):
    return json.loads(Path(name).read_text())

def check_dump(path,expected,epoch,nleaf,step=8,finest=14,source_mode=63,birth_level=None):
    with h5py.File(path) as f:
        def attr(k):
            return np.asarray(f['header'].attrs[k]).item()
        assert source_mode in (63,127)
        assert attr('qumond_source_mode')==source_mode and attr('qumond_birth_level')==(finest if birth_level is None else birth_level)
        assert attr('qumond_source_generation')==attr('nstep_coarse')==step
        np.testing.assert_allclose(attr('aexp'),epoch,atol=0,rtol=1e-11)
        total=np.zeros(5)
        minimum=np.full(4,np.inf)
        maximum=-minimum
        count=0
        for level in range(8,finest+1):
            name=f'level_{level}'
            gas=f['hydro'][name]
            flags=f['amr'][name]['son_flag']
            gravity=f['gravity'][name]
            volume=8.**(-level)
            for first in range(0,flags.size,262144):
                sl=slice(first,first+262144)
                leaf=flags[sl]==0
                if not leaf.any():
                    continue
                d,px,py,pz,e,tag,mask=[gas[f'uold_{i}'][sl][leaf] for i in (1,2,3,4,5,18,19)]
                count+=len(d)
                assert d.min()>0
                thermal=(e-.5*(px*px+py*py+pz*pz)/d)/d
                values=np.stack([d,thermal,tag/d,mask/d])
                assert np.isfinite(values).all() and thermal.min()>0
                minimum=np.minimum(minimum,values.min(1))
                maximum=np.maximum(maximum,values.max(1))
                a2=sum(gravity[f'f_{i}'][sl][leaf]**2 for i in (1,2,3))
                total+=volume*np.array([d.sum(),e.sum(),tag.sum(),mask.sum(),a2.sum()])
        assert count==nleaf
        np.testing.assert_allclose(total[:4],expected,rtol=1e-8,atol=0)
        assert minimum[2]>=8/128-1.e-8 and maximum[2]<=finest/128+1.e-8
        assert minimum[3]>=-1.e-8 and maximum[3]<=1+1.e-8 and maximum[3]>.5
        return dict(minimum=minimum.tolist(),maximum=maximum.tolist(),rms=float(np.sqrt(total[4])),
                    leaves=count,bytes=path.stat().st_size)

def main(source_mode=63, birth_level=14):
    assert birth_level in (11,14,22)
    finest=min(birth_level,14)
    log=Path('rank_0.log').read_text()
    assert 'Run completed' in log and 'RAR_QUMOND_FRESH_V1' in log
    assert log.count('IC/namelist omega_b consistent:')>=finest-7
    assert re.search(rf'RAR_BIRTH_MASK slot=19 min_level=\s*{birth_level}\s+cut=\s*0\.500',log)
    for lev in range(8,finest+1):
        for k in (13,14):
            assert f'Reading file ic{lev}/ic_pvar_000{k}' in log
    log=re.sub(r'RAR_GLOBAL_INVENTORY_V([12])\s*',r'RAR_GLOBAL_INVENTORY_V\1',log)
    steps=np.arange(9)
    end=records(log,'RAR_QUMOND_EVOLVE_END_V1',5)
    np.testing.assert_array_equal(end[:,0],steps)
    np.testing.assert_allclose(end[:,3],.0425,atol=1e-12,rtol=0)
    np.testing.assert_allclose(end[:,2]-end[:,1],end[:,3],atol=1e-11,rtol=0)
    np.testing.assert_allclose(end[1:,1],end[:-1,2],atol=1e-11,rtol=0)
    pub=records(log,'RAR_QUMOND_PUBLICATION_V1',10)
    assert np.isfinite(pub).all() and len(pub)>=19 and np.all(pub[:,9]>0)
    assert np.max(abs(pub[:,5:7]))<=1e-9 and np.max(abs(pub[:,7]))<=1e-12
    last=pub[np.r_[np.diff(pub[:,0])!=0,True]]
    np.testing.assert_array_equal(last[:,0],steps)
    np.testing.assert_allclose(last[:,1],end[:,2],rtol=0,atol=1e-11)
    old=read('baseline.json')
    assert pub[0,2]==old['leaves']
    np.testing.assert_allclose(pub[0,9],old['rms_force'][0],rtol=5e-8,atol=0)
    for label in ('before_native_return','after_native_return','before_native_seed','after_native_seed',
                  'before_native_birth','after_native_birth'):
        inv=records(log,'RAR_GLOBAL_INVENTORY_V1'+label,34)
        np.testing.assert_array_equal(inv[:,0],steps)
        assert np.isfinite(inv).all() and np.all(inv[:,2]==19) and not inv[:,23:].any()
        assert np.all(inv[:,7]>0)
        np.testing.assert_allclose(inv[:,3],old['gas_mass'],rtol=1e-8)
        np.testing.assert_allclose(inv[:,20],old['level_tag_mass'],rtol=1e-8,atol=0)
        np.testing.assert_allclose(inv[:,21],old['mask_mass'],rtol=1e-5,atol=0)
    heat=records(log,'RAR_GLOBAL_INVENTORY_V2after_cooling',36)
    assert np.isfinite(heat).all() and np.all(heat[:,4]==19)
    for i in steps:
        np.testing.assert_array_equal(np.sort(heat[heat[:,0]==i,3]),np.arange(8,birth_level+1))
    if birth_level==22:
        # All levels have cooling records, including those without a grid.
        before=records(log,'RAR_GLOBAL_INVENTORY_V2before_cooling',36)
        np.testing.assert_array_equal(before[:,:5],heat[:,:5])
        assert np.isfinite(before).all()
        idle=heat[:,3]>14
        np.testing.assert_allclose(before[idle,5:],heat[idle,5:],rtol=1e-12,atol=0)
        np.testing.assert_array_equal(inv[:,22],old['leaves'])
    assert np.all(np.diff(inv[:,1])>0)
    dump=check_dump(Path('output_00001/data_00001.h5'),inv[7,[3,7,20,21]],inv[7,1],inv[7,22],finest=finest,source_mode=source_mode,birth_level=birth_level)
    np.testing.assert_allclose(dump['rms'],last[7,9],atol=0,rtol=1e-7)
    ref=Path('parent.log').read_text()
    base=records(ref,'RAR_QUMOND_PUBLICATION_V1',10)
    coarse=base[np.r_[np.diff(base[:,0])!=0,True]][:len(steps)]
    np.testing.assert_allclose(coarse[:,:2],last[:,:2],atol=1e-11,rtol=0)
    times=np.array(re.findall(r'Time elapsed since last coarse step:\s*([.0-9]+) s',log),float)
    assert len(times)==9 and np.all(times>0)
    print(json.dumps(dict(completed_steps=9,checkpoint_step=8,checkpoint=dump,aexp=inv[:,1].tolist(),
          gas_mass=inv[:,3].tolist(),mask_mass=inv[:,21].tolist(),force_ratio_to_parent=(last[:,9]/coarse[:,9]).tolist(),
          max_residual=np.max(abs(pub[:,5:7])),iterations=pub[:,3:5].tolist(),step_seconds=times.tolist(),
          median_after_startup_excluding_io=np.median(times[1:8])),indent=2,allow_nan=False))

if __name__=='__main__':
    main()
