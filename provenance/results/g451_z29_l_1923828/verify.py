"""Verify both z29 writer receipts using compact metadata."""
import csv
import json
import math
from pathlib import Path
import subprocess

if not __debug__:
    raise SystemExit('Run without -O')
here = Path(__file__).resolve().parent
billing = {r['JobIDRaw']:r for r in csv.DictReader((here/'accounting.psv').open(),delimiter='|')}
for model,job,step in [('l','1923828',1340),('q','1913546',959)]:
    path = here.parent/f'g451_z29_{model}_{job}'
    assert (path/'COMPLETE').read_text().strip()==f'G451_Z29_VERIFIED {model}'
    state = billing[job]
    assert state['State']=='COMPLETED' and state['ExitCode']=='0:0'
    s=json.loads((path/'summary.json').read_text())
    assert s['model']==model and s['step']==step and math.isclose(s['aexp'],1/30,rel_tol=1e-12)
    assert s['active_stars']==s['cumulative_births']==s['sinks']==0
    assert s['particles']==(51043042 if model=='l' else 0)
    if model=='l':
        subprocess.run(['sha256sum','--strict','--quiet','-c','artifacts.sha256'],cwd=path,check=True)
        header=json.loads((path/'header.json').read_text())
        assert header['match'] and header['header']==header['hdf5']
        assert header['hdf5']['total']==header['hdf5']['dm']==s['particles']
    print(model,step,s['peak_tagged_hydrogen_cm3'],s['checkpoint_bytes'],state['ElapsedRaw'])
