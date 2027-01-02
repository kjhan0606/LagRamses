"""Compare the same six LLF updates from G451 output 5. No snapshot reads."""
import json
from math import isclose, isfinite
from pathlib import Path
import re
import sys


def check(value, reason):
    if not value:
        raise ValueError(reason)


def read(text, ranks):
    for pattern in [rf'Working with nproc =\s*{ranks} for ndim = 3',
                    rf'RAR_LCDM_PRIMORDIAL_RESTART_TEST_V1\s+{ranks}\s+1020\b',
                    r'RAR_LCDM_RESTORED_DM_V1\s+51043042\b',
                    'FFTW3 CPU direct Poisson solver enabled', 'FFT direct solve DONE',
                    'Abort on fine MG nonconvergence = T']:
        check(re.search(pattern,text),pattern)
    if ranks==128:
        for pattern in [r'RAR_LCDM_REPARTITION_V1\s+32\s+128\b','Particle redistribution done.',
                        'Variable-ncpu restart block done, entering time step','Run completed']:
            check(re.search(pattern,text),pattern)
    else:
        check('streaming restore with saved Hilbert ownership' in text,'layout')
    times, total = [[float(x) for x in re.findall(p+r':\s+(\S+)\s+s',text)]
                    for p in ('Time elapsed since last coarse step','Total running time')]
    check(len(times)==len(total)==6 and all(isfinite(t) and t>0 for t in times+total),'duration')
    for i in range(1,6):
        check(abs(total[i]-total[i-1]-times[i])<.04,'step clock')
    rows=[]
    for part in re.split(r'RAR_GLOBAL_INVENTORY_V1\s*after_cooling',text)[1:]:
        row = list(map(float,part.split()[:33]))
        check(len(row)==33 and all(map(isfinite,row)) and row[2]==18 and row[22]==51043042,'inventory')
        check(row[0]==1020+len(rows) and row[1]>(rows[-1][1] if rows else .025),'step')
        rows.append(row)
    check(len(rows)==6,'coverage')
    return dict(seconds=times,total=total,rows=rows)


def compare(a,b):
    for x,y in zip(a['rows'],b['rows'],strict=True):
        for k,(u,v) in enumerate(zip(x,y,strict=True)):
            if k==29:  # traversal count varies with the Hilbert partition
                continue
            tol = 0 if k in (0,2,21,22) else 1e-11 if k==1 else 1e-7
            check(isclose(u,v,rel_tol=tol,abs_tol=1e-25), (x[0],k,u,v))
    base,trial=[sum(data['seconds'][1:])/5 for data in (a,b)]
    return dict(seconds32=base,seconds128=trial,speedup=base/trial,cpu_ratio=4*trial/base,
                startup_inclusive_ratio=a['total'][-1]/b['total'][-1],
                scope='Timing and global inventory only. No cell or particle equivalence test.')


if __name__=='__main__':
    baseline = read(Path('reference.log').read_text(),32)
    if sys.argv[1:]==['--test']:
        from copy import deepcopy
        for k in (1,3,20,21,22):
            altered=deepcopy(baseline)
            altered['rows'][1][k]+=1
            try:
                compare(baseline,altered)
            except ValueError:
                continue
            raise RuntimeError('accepted corrupted record')
        check(compare(baseline,baseline)['speedup']==1,'identity')
        print('Reference and five rejection cases passed')
    else:
        trial=read(Path('rank_0.log').read_text(),128)
        print(json.dumps(dict(reference=baseline,trial=trial,comparison=compare(baseline,trial)),
                         allow_nan=False,indent=2))
