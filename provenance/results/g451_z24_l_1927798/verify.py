"""Verify the compact LCDM receipt against the preceding G451 output."""
import csv
import json
import math
from pathlib import Path
import subprocess

if not __debug__:
    raise SystemExit('Run without -O')
here = Path(__file__).resolve().parent
prior = here.parent/'g451_z29_l_1923828'
for folder in (prior, here):
    subprocess.run(['sha256sum','--strict','--quiet','-c','artifacts.sha256'],cwd=folder,check=True)
def read(name):
    return json.loads((here/name).read_text())
def verify_subset(name, files):
    lines = (here/name).read_text().splitlines()
    chosen = [line for line in lines if line[66:] in files]
    assert {line[66:] for line in chosen} == set(files)
    subprocess.run(['sha256sum','--strict','--quiet','-c','-'],cwd=here,check=True,
                   text=True,input=''.join(line+'\n' for line in chosen))
verify_subset('inputs.sha256',['effective.nml'])
verify_subset('checkpoint.sha256',['output_00007/COMPLETE','output_00007/info_00007.txt'])
assert (here/'COMPLETE').read_text().strip() == 'G451_Z24_VERIFIED l'
assert (here/'output_00007/COMPLETE').read_text().strip() == '00007'
with (here/'accounting.psv').open() as stream:
    bill = {row['JobIDRaw']:row for row in csv.DictReader(stream, delimiter='|')}
for key in ('1927798','1927798.0'):
    row = bill[key]
    assert row['State']=='COMPLETED' and row['ExitCode']=='0:0' and int(row['AllocCPUS'])==32
before = json.loads((prior/'summary.json').read_text())
now = read('summary.json')
pop, head, replay = read('population.json'), read('header.json'), read('overlap.json')
assert now['model']==before['model']=='l'
assert now['step']==pop['after']['step']==head['step']==1567
assert before['step']==replay['step']==pop['before']['step']==1340
assert math.isclose(before['aexp'],1/30,rel_tol=1.e-12)
assert math.isclose(now['aexp'],.04,rel_tol=1.e-12)
assert replay['saved_aexp']==before['aexp']
assert head['match'] and head['header']==head['hdf5']
assert head['header']['total']==head['header']['dm']==now['particles']==51043042
assert now['active_stars']==now['cumulative_births']==pop['new_stars']==now['sinks']==0
key = 'peak_tagged_hydrogen_cm3'
print('updates, elapsed seconds, ratio of tagged density peaks',
      now['step']-before['step'],bill['1927798']['ElapsedRaw'],now[key]/before[key])
