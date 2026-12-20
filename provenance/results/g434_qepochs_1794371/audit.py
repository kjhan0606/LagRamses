"""Compare completed updates only. A failed parent never becomes a science run."""
import json
from pathlib import Path
import re
import sys

import numpy as np
sys.path.insert(0, str(Path.cwd() / 'tests'))
from check_qumond_cosmo_step import records

START = 276
BASE = Path('/gpfs/kjhan/RAR_QUMOND/runs')
PARENT = BASE/'qumond_g434_sources_1765640'
REPLAY = BASE/'g434_qwork_CnHthPSQ'
HALF = BASE/'g434_q279_half_p6G6pWrj'


def extract(text, split):
    # Stop at the start of the fourth original update. No record from
    # that failed interval contributes to a field or gas difference.
    stop = START + 3*split
    boundary, = re.finditer(r'RAR_QUMOND_EVOLVE_BEGIN_V1\s+'+str(stop)+r'\s', text)
    text = text[:boundary.start()]
    if re.search(r'failed to converge|did not converge|NaN/Inf|ERROR:|FATAL:|neg(?:_cells)?=\s*[1-9]', text, re.I):
        raise ValueError('Invalid prefix')
    end = records(text, 'RAR_QUMOND_EVOLVE_END_V1', 5)
    field = records(text, 'RAR_QUMOND_PUBLICATION_V1', 10)
    gas = records(re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1',text),
                  'RAR_GLOBAL_INVENTORY_V1after_native_birth', 33)
    end, gas = [table[table[:,0] >= START] for table in (end, gas)]
    for table in (end, gas):
        assert np.isfinite(table).all()
        np.testing.assert_array_equal(table[:,0], np.arange(START, stop))
    np.testing.assert_allclose(end[:,3], .085/split, rtol=0, atol=1e-12)
    np.testing.assert_allclose(end[:,2]-end[:,1], end[:,3], rtol=0, atol=1e-11)
    np.testing.assert_allclose(end[:-1,2], end[1:,1], rtol=0, atol=1e-11)
    assert (np.diff(gas[:,1])>0).all() and np.all(gas[:,[3,7,20]]>0)
    assert not gas[:,[22,23,24,29,30,31,32]].any()
    assert np.isfinite(field).all() and np.abs(field[:,5:7]).max()<=1e-9
    assert np.abs(field[:,7]).max()<=1e-12
    result = []
    for i in range(split-1, len(end), split):
        row = gas[i]
        final = field[field[:,0]==row[0]][-1]
        assert abs(final[1]-end[i,2])<1e-11 and final[2]==row[21] and final[9]>0
        result.append(dict(update=int(row[0]), time=end[i,2], a=row[1], leaves=int(row[21]),
                           mass=row[3], tracer=row[20], total_gas_energy=row[7],
                           momentum=row[4:7].tolist(), rms_force=final[9]))
    return result


def compare(base, trial):
    assert len(base)==len(trial)==3
    result=[]
    for a,b in zip(base,trial):
        if abs(a['time']-b['time'])>1e-11:
            raise ValueError('Different code times')
        diff = {k:b[k]/a[k]-1 for k in ('mass','tracer','total_gas_energy','rms_force','a')}
        result.append(dict(base=a['update'], trial=b['update'], time=a['time'],
                           relative=diff, leaf_change=b['leaves']-a['leaves'],
                           absolute_momentum_change=float(np.linalg.norm(
                               np.subtract(b['momentum'],a['momentum'])))))
    return result


def main():
    original = extract((PARENT/'rank_0.log').read_text(),1)
    np.testing.assert_allclose(original[-1]['time'], -53.1314181093044, atol=1.e-11, rtol=0)
    assert original[-1]['leaves']==72843177
    assert not any(any(r['relative'].values()) for r in compare(original,original))
    shifted = [dict(item) for item in original]
    shifted[0]['time'] += .0425
    try:
        compare(original, shifted)
    except ValueError:
        pass
    else:
        raise AssertionError('Mismatched clocks passed')
    report = dict(original=original, scope='Three pre-failure epochs only. Global diagnostics cannot certify local positivity, mesh identity or convergence.')
    if sys.argv[1]=='compare':
        replay = extract((REPLAY/'rank_0.log').read_text(),1)
        half = extract((HALF/'rank_0.log').read_text(),2)
        report.update(replay=replay, half=half, restart_and_placement=compare(original,replay),
                      half_vs_replay=compare(replay,half), half_vs_original=compare(original,half))
        report['half_gate'] = (HALF/'COMPLETE').is_file()
        report['reproduced'] = (REPLAY/'DIAGNOSTIC_ONLY').is_file()
        if (REPLAY/'observed.json').is_file():
            report['probe'] = json.loads((REPLAY/'observed.json').read_text())
    Path('epochs.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')


if __name__=='__main__':
    main()
