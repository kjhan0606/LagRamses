"""Read only named G451 production, restart and validation inputs."""
from pathlib import Path
import argparse
import hashlib
import json
from collections import Counter

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--paths", type=Path, help="Write named paths and resolved targets to a new text file")
options = parser.parse_args()
base = Path("/gpfs/kjhan/RAR_QUMOND")
assert __debug__ and json.loads((base/'project_identity.json').read_text())['source_root']=='/home/kjhan/BackUP/rar'
tools = Path(__file__).resolve().parents[3]/'provenance/tools'
runs = base/'runs'
stage = base/'initial_conditions/g451_reader_inputs_1914681'
build = base/'builds'
checked = {}
missing = []
tables = {}
refs = {}
protected = set()

def protect(path):
    protected.update((path, path.resolve(strict=True)))


def verify(folder, *names, only=None):
    for name in names:
        record = folder/name
        protect(record)
        counts=Counter()
        seen = set()
        for line in record.read_text().splitlines():
            sha, item = line.split(maxsplit=1)
            if only is not None and item not in only:
                continue
            seen.add(item)
            path = folder/item
            try:
                size = path.stat().st_size
            except FileNotFoundError:
                missing.append(str(path))
                continue
            key = path.resolve()
            protected.update((path, key))
            assert key not in refs or refs[key] == sha, path
            refs[key]=sha
            if size<=2**20 or path.name in ('ramses_final3d', 'camblib.so'):
                if key not in checked:
                    checked[key] = hashlib.sha256(path.read_bytes()).hexdigest()
                assert checked[key] == sha, path
                counts['digest']+=1
            else:
                counts['presence_only']+=1
        if only is not None and seen != only:
            raise ValueError(f"Missing entries in {record}: {sorted(only - seen)}")
        tables[str(record)]=dict(counts)

verify(stage, 'artifacts.sha256', 'inputs.sha256', 'views.sha256')
verify(base/'analysis/zoom_first_mass_1801836', 'artifacts.sha256')
for model,lo,hi,early in [('l',1914115,1914693,1801736), ('q',1914116,1914869,1801737)]:
    prior = runs/f'g451_capped_reader_{lo}'
    first = runs/f'g451_first_{model}_{hi}'
    verify(prior,'artifacts.sha256','inputs.sha256','parents.sha256','reader_fields.sha256','logs.sha256')
    verify(first,'artifacts.sha256','inputs.sha256')
    verify(runs/f'g451_first_{model}_{early}','artifacts.sha256','logs.sha256')
    assert (first/'effective.nml').read_bytes()==(stage/model/'effective.nml').read_bytes()
    for level in range(8,12):
        assert (prior/f'ic{level}').samefile(stage/model/f'ic{level}')
    low, high = prior/'ic12', stage/model/'ic12'
    keys = {p.name for p in high.glob('ic_*')}
    assert 'ic_refmap' in keys and keys == {p.name for p in low.glob('ic_*')}
    for key in keys:
        assert (low/key).samefile(high/key)==(key!='ic_refmap'),key
    assert not (prior/'ic13').exists() and (stage/model/'ic13').is_dir()
for short in ['epoch_l_1801900','epoch_q_1801899','resume_l_1802556','resume_q_1802555',
              'extend_l_1804770','extend_q_1804769','step621_l_1804836','step621_q_1804835','z39_q_1910324']:
    verify(runs/('g451_'+short),'artifacts.sha256')
verify(build,tools/'g451_lcdm_restart.sha256')
verify(build/'g451_live_reader_l_1897471','artifacts.sha256','binary.sha256','parents.sha256')
for flavor,job in [('birth_sync',1916390),('cooling',1915893)]:
    release=build/f'g451_l13_q_{flavor}_{job}'
    verify(release,tools/f'g451_l13_q_{flavor}.sha256','parents.sha256')
    verify(runs/'g451_first_q_1914869',release/'baseline.sha256')

# Job 1919627 compares the existing restart snapshots and their per-rank logs.
transition = runs/'g451_q_transition_Zlm22Usm'
verify(transition, 'snapshots.sha256', 'inputs.sha256', 'stage.sha256', 'parents.sha256')
arms = [transition/f'{level}/b/{arm}' for level in ('l13', 'l12') for arm in ('through', 'cut', 'resume')]
arms.append(transition/'fallback/b/resume')
for arm in arms:
    protect(arm/'runtime.txt')
    for rank in range(4):
        protect(arm/f'rank_{rank}.log')
protect(transition/'claimed/id')
protect(transition/'FAILED')

# Job 1919683 reproduces the transfer tables, without reading the GRAFIC cubes.
ic = base/'initial_conditions'
analysis = base/'analysis'
gauge_reference = analysis/'qumond_z99_l13_1767533'
gauge_camb = analysis/'qumond_z99_initial_1758428'
verify(gauge_reference, 'artifacts.sha256', only={'fine_tighter/samples.npz', 'fine_tighter/settings.json'})
verify(gauge_camb, gauge_reference/'camb_binaries.sha256')
protect(gauge_camb/'source/camb')
verify(ic/'lcdm_peak_l13_ic_1772684', 'artifacts.sha256', only={'transfer_z99.dat'})
verify(ic/'qumond_peak_l13_ic_1768731', 'inputs.sha256', only={'transfer_z99.dat'})
paired = ic/'g451_l13_ic_pair_1912083'
verify(paired, 'inputs.sha256', only={'l/music.conf', 'q/music.conf'})
verify(paired, 'artifacts.sha256', only={'l/music.log', 'q/music.log'})
for model in ('l', 'q'):
    protect(paired/model/'music.conf_log.txt')

# Job 1919689 uses the already checked G451 extend outputs and this geometry.
clock = runs/'g451_force_clock_1900095'
verify(clock, 'inputs.sha256', only={'geometry.json'})
print(json.dumps(dict(manifests=len(tables),distinct=len(refs),hashed=len(checked),metadata_only=len(refs)-len(checked),
                      protected_paths=len(protected),
                      missing=missing,read_bytes=sum(p.stat().st_size for p in checked)),indent=2))
# Also protect manifest files, including the source records themselves.
# Emit resolved targets on request to cross-check later deletion lists.
assert not missing
if options.paths:
    with options.paths.open("x") as output:
        for path in sorted(protected):
            print(path, file=output)
