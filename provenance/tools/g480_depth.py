"""Global mass mixing and fine-step workload by adaptive depth."""
import hashlib
import json
import re
import sys
from pathlib import Path
from g480_deep import census, config, REF
from rar_dwarf_rank import write


def mix(bins,cut):
    numbers = [sum(bins[l][j] for l in range(cut,18)) for j in range(4)]
    coarse = sum(n*w for n,w in zip(numbers,(512,64,8,0)))
    mass = coarse+numbers[3]
    return dict(n8=numbers[0],n9=numbers[1],n10=numbers[2],n11=numbers[3],
                heavy_fraction=coarse/mass if mass else None)


def main(root,n):
    assert n in (51,64)
    assert (root/'effective.nml').read_text()==config(64)
    digest = hashlib.sha256()
    lines,steps,dt = [],[],[]
    fine = 0
    with (root/'run.log').open('rb') as f:
        for raw in f:
            digest.update(raw)
            if b'G480_CENSUS' in raw:
                lines.append(raw.decode())
            if b'Fine step=' in raw:
                m = re.search(rb'Fine step=\s*(\d+) .*dt=\s*(\S+)',raw)
                assert int(m[1])==fine and float(m[2])>0
                fine += 1
                dt.append(float(m[2]))
            if b'Main step=' in raw:
                k = int(raw.split(b'Main step=')[1].split()[0])
                assert len(steps)+1==k and dt
                steps.append(dict(fine_steps=len(dt),dt_min=min(dt),dt_max=max(dt)))
                dt = []
                if k==n:
                    break
        assert len(steps)==n
        Path('prefix.txt').write_text(f'{f.tell()} {digest.hexdigest()}\n')
    initial = {int(k):v for k,v in json.loads((REF/'reader.json').read_text())['initial_counts'].items()}
    history = census(''.join(lines),initial,n)
    if n==64:
        assert json.loads(json.dumps(history))==json.loads((root/'evolution.json').read_text())['history']
    rows = []
    for k,row in history.items():
        for cut in range(12,18):
            m = mix(row['bins'],cut)
            if cut==12:
                assert m['n8']+m['n9']+m['n10']==row['coarse_above_ic']
                assert row['above_ic']==row['coarse_above_ic']+m['n11']
            rows.append(dict(step=k,a=row['a'],top=row['top_occupied'],**steps[k-1],cut=cut,**m))
    write(Path('depth.csv'),rows)


if __name__=='__main__':
    assert mix({17:[0,0,1,8,0]},17)['heavy_fraction']==.5
    assert mix({17:[0]*5},17)['heavy_fraction'] is None
    main(Path(sys.argv[1]),int(sys.argv[2]))
