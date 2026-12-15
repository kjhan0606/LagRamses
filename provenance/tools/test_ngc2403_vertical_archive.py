"""Check the two Slurm payloads without opening snapshots or running a solver."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]


def payload(script):
    # Expand only the literal one-level brace lists in the two archive commands.
    line = script.replace("\\\n", " ").split('git -C "$repo" archive "$revision" ',1)[1]
    line, _ = line.split('| tar -x -C revision',1)
    for word in line.split():
        if not re.fullmatch(r"provenance/[a-zA-Z0-9_./]+(?:\{[a-zA-Z0-9_.,]+\}[a-z.]*)?",word):
            raise ValueError(word)
        prefix,brace,rest = word.partition("{")
        if brace:
            group,suffix = rest.split("}")
            yield from (prefix+name+suffix for name in group.split(","))
        else:
            yield prefix


CHECK = """
import csv, importlib, itertools, json, pathlib, sys
root = pathlib.Path.cwd()/'provenance'
sys.path.insert(0,str(root/'tools'))
job = importlib.import_module(sys.argv[1])
assert set(job.RUNS)=={'05','07'}
ref = root/'results'/'ngc2403_ml_newton_1284238'
with (ref/'comparison.csv').open() as stream:
    rows = list(csv.DictReader(stream))
assert len(rows)==64
r = [float(row['radius_kpc']) for row in rows]
assert 1.<r[0] and all(a<b for a,b in zip(r,r[1:])) and r[-1]<32
for label in job.RUNS:
    for model in ('newton','qumond'):
        assert all(float(row[model+'_ml'+label])>0 for row in rows)
if sys.argv[1].endswith('_grids'):
    from scipy.optimize import linprog
    assert [r[i] for i in (0,4,8,9,13,17)]==job.PAIR['inner_kpc']+job.PAIR['outer_kpc']
    src = root/'results'/'rar_ngc2403_fr02_recovery_20261108'/'gate512'
    contract = json.loads((src/'source_contract.json').read_text())
    assert abs(contract['unit_length_cm']/job.KPC_CM-64)<1.e-8
    assert json.loads((ref/'summary.json').read_text())['newtonian_fields'][0]['unit_time_s']>0
    for name in ('star_profile_code.dat','hi_profile_code.dat'):
        lines = (src/name).read_text().splitlines()[1:]
        assert lines and all(len(line.split())==2 for line in lines)
    with (root/'results'/'ngc2403_external_halo_1324385'/'halo.csv').open() as stream:
        pairs = [(float(row['stellar_offset_dex']),float(row['c_offset_dex']))
                 for row in csv.DictReader(stream) if float(row['distance_mpc'])==3.16]
    assert sorted(pairs)==list(itertools.product((-.15,0,.15),(-.11,0,.11)))
"""


class ArchiveTest(unittest.TestCase):
    def test_isolated_imports(self):
        for name in ('ngc2403_vertical','ngc2403_vertical_grids'):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                script = ROOT/'provenance/tools'/(name+'.sbatch')
                subprocess.run(['bash','-n',script],check=True)
                self.assertEqual(script.read_bytes(),subprocess.check_output(
                    ["git","show","HEAD:"+str(script.relative_to(ROOT))],cwd=ROOT))
                files = list(payload(script.read_text()))
                subprocess.run(['git','ls-files','--error-unmatch','--',*files],
                               cwd=ROOT,check=True,stdout=subprocess.DEVNULL)
                for entry in files:
                    target = Path(tmp)/entry
                    target.parent.mkdir(exist_ok=True,parents=True)
                    target.write_bytes(subprocess.check_output(
                        ["git","show","HEAD:"+entry],cwd=ROOT))
                subprocess.run([sys.executable,'-I','-B','-c',CHECK,name],cwd=tmp,check=True,
                               env=dict(os.environ,MPLCONFIGDIR=tmp,OPENBLAS_NUM_THREADS='1',
                                        OMP_NUM_THREADS='1',MKL_NUM_THREADS='1'))
