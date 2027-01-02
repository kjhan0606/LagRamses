"""Compare archived G451 MPI wall clocks for matched updates."""
import csv
from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path
import subprocess

if not __debug__:
    raise SystemExit('Run without -O')
here = Path(__file__).resolve().parent
previous = here.parent
l32 = previous/'g451_l4_32_1897532'
l128 = here/'l128'
lcheck = previous/'g451_l4_check_1897595'
qcheck = previous/'g451_q4_check_1897349'
for path in [here/'l',here/'q',lcheck,qcheck]:
    subprocess.run(['sha256sum','--strict','--quiet','-c',
                    'artifacts.sha256' if path.parent==here else 'grammar.sha256'],cwd=path,check=True)


def read(path):
    return json.loads(path.read_text())


def inputs(folder):
    hashes = {name:digest for digest,name in (r.split() for r in (folder/'inputs.sha256').read_text().splitlines())}
    for name in ('effective.nml','parents.sha256'):
        assert sha256((folder/name).read_bytes()).hexdigest() == hashes[name]
    return [hashes[k] for k in ('effective.nml','parents.sha256','ramses_final3d')]


assert inputs(l32)==inputs(l128)
assert (here/'l/COMPLETE').read_text().strip()=='G451_L128_VERIFIED_paired'
assert (here/'q/COMPLETE').read_text().strip()=='G451_Q128_DIAGNOSED_terminal'
assert not read(here/'q/diagnosis.json')['evolved_mesh_available']
jobs = {r['JobID']:r for r in csv.DictReader((here/'jobs.psv').open(),delimiter='|')}
assert jobs['1896552']['State']=='FAILED'
for k in ('step','aexp','leaves','active_stars','sinks'):
    assert read(l32/'summary.json')[k]==read(l128/'summary.json')[k]
assert read(l32/'summary.json')['step']==576
assert read(lcheck/'history32.json')['cost']['delta_ln_a']==read(here/'l/history128.json')['cost']['delta_ln_a']


def timing(job, folder):
    row = jobs[str(job)]
    assert row['State']=='COMPLETED'
    n = int(row['AllocCPUS'])
    record = read(folder/f'history{n}.json')
    assert record['ranks']==n and len(record['seconds'])==4
    update = sum(record['seconds'][1:])/3
    elapsed = int(row['ElapsedRaw'])
    wait = (datetime.fromisoformat(row['Start'])-datetime.fromisoformat(row['Submit'])).total_seconds()
    return n,update,elapsed,wait


print('first_job,second_job,ranks1,ranks2,seconds1,seconds2,speedup,core_cost_ratio,whole_job_speedup,extra_wait_s')
for i,j,left,right in [(1898619,1898618,here/'l',here/'l'),(1897532,1898618,lcheck,here/'l'),
                       (1897269,1897270,qcheck,qcheck)]:
    n,a,t,w = timing(i,left)
    m,b,u,v = timing(j,right)
    print(f'{i},{j},{n},{m},{a:.3f},{b:.3f},{a/b:.3f},{m*b/(n*a):.3f},{t/u:.3f},{v-w:.0f}')
