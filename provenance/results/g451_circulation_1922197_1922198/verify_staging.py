"""Exercise the batch staging functions against small disposable writer and report fixtures."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import hashlib
import json
import os
import shutil
import sys

source = Path(__file__).resolve().parents[2]/"tools"
batch = (source/'g451_circulation.sbatch').read_text()
snippet = batch[batch.index('py=/home/'):batch.index('case $mode in')]
def sha(entry):
    return hashlib.sha256(entry.read_bytes()).hexdigest()

def manifest(path, items):
    path.write_text(''.join(f"{sha(path.parent/file)}  {file}\n" for file in items))

def trial(mode, fail=None):
    with TemporaryDirectory() as root:
        base = Path(root)
        out = base/'out'
        out.mkdir()
        tools = batch.split('for f in ',1)[1].split('; do',1)[0].replace(chr(92), ' ').split()
        for tool in tools:
            shutil.copy(source/f"{tool}.py", out)
        first = mode == 'first'
        stamp = 'b'*40
        parent = base/'analysis'/('g451_l13_report_first_31' if first else 'g451_pair_update_31')
        parent.mkdir(parents=True)
        (parent/'revision.txt').write_text(stamp+'\n')
        (parent/'COMPLETE').write_text(('G451_L13_REPORT_VERIFIED first' if first else 'G451_PAIR_VERIFIED z39')+'\n')
        number = '00001' if first else '00005'
        prefix = 'g451_l13_epoch' if first else 'g451_z39'
        paths, files = [], []
        for key, job in (('l', 41), ('q', 42)):
            folder = base/'runs'/f'{prefix}_{key}_{job}'
            output = folder/f'output_{number}'
            output.mkdir(parents=True)
            snapshot = output/f'data_{number}.h5'
            snapshot.write_text(key)
            paths.append(str(snapshot))
            (folder/'COMPLETE').write_text(('G451_L13_EPOCH_VERIFIED ' if first else 'G451_Z39_VERIFIED ')+key+'\n')
            (folder/'policy.json').write_text(json.dumps({'hydro_transport':'llf_sonic_minmod'}))
            solver='hllc' if fail=='solver' and key=='l' else 'llf'
            (folder/'effective.nml').write_text(f"riemann='{solver}'\nslope_type=9\n")
            manifest(folder/'inputs.sha256', ['effective.nml'])
            manifest(folder/'checkpoint.sha256', [snapshot.relative_to(folder)])
            manifest(folder/'artifacts.sha256', ['policy.json','inputs.sha256'])
            files += [folder/'artifacts.sha256', folder/'checkpoint.sha256']
            if fail=='writer' and key=='q':
                snapshot.write_text("tampered")
        name = 'parents.sha256' if first else 'sources.sha256'
        manifest(parent/name,files)
        if fail=='path':
            paths.reverse()
        (parent/'snapshots.txt').write_text(('\n'.join(paths) if first else 'z39 '+' '.join(paths))+'\n')
        products = ['snapshots.txt', name, 'revision.txt']
        for name in ('report.json',) if first else ('report.json','measurements.json'):
            (parent/name).write_text("{}")
            products.append(name)
        manifest(parent/'artifacts.sha256', products)
        if fail=='report':
            (parent/'report.json').write_text("stale")
        state = {str(f):sha(f) for d in ('analysis','runs') for f in (base/d).rglob('*') if f.is_file()}
        result=run(['bash','-c','set -Eeuo pipefail\n'+snippet+'\nregistered_pair 31 '+stamp+' 41 42\n'],
                   env=dict(os.environ, base=str(base), out=str(out), mode=mode),
                   cwd=out, text=True, capture_output=True)
        if (result.returncode==0) != (fail is None):
            raise RuntimeError((mode,fail,result.returncode,result.stderr))
        assert (out/'pairs.txt').exists() == (fail is None)
        assert state == {str(f):sha(f) for d in ('analysis','runs') for f in (base/d).rglob('*') if f.is_file()}
        print(mode, fail or 'valid', 'rejected' if fail else 'accepted', 'inputs unchanged')

for mode in ('first','z39'):
    for fail in (None,'path','writer','report'):
        trial(mode,fail)
trial('z39','solver')
