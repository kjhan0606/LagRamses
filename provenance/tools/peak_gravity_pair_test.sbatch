#!/bin/bash
#SBATCH --job-name=rar-grav-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_gravity_pair_test_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_gravity_pair_test_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_gravity_pair_test_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_gravity_pair_test.sbatch")
git -C "$repo" show "$1:provenance/tools/peak_gravity_pair.py" > compare.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB - <<'PY'
import json, subprocess
from pathlib import Path
for dirname in ('l','q'):Path(dirname).mkdir()
for left,right,label in [('nzoom','qzoom','newton'),('early','qzoom','lcdm'),('l','q','lcdm')]:
    for name, mode, total in [('l',left,4.),('q',right,8.)]:
        p=Path(name)
        (p/'summary.json').write_text(json.dumps({'a':.01,'dx_kpc':.1,'mode':mode,'8':{'n':1},'16':{'n':1}}))
        (p/'gravity.tsv').write_text(f'0 0 0 8 2 {total} {total}\n0 0 0 16 2 {total} {total}\n')
    out=json.loads(subprocess.check_output(['/home/kjhan/miniconda3/bin/python','-IsB','compare.py']))
    assert all(out[r]['matched']==1 and label in out[r] and out[r]['qumond']['positive_total']==1 for r in ('8','16'))
    assert abs(out['8']['total_log_ratio_p10_p50_p90'][1]-0.3010299956639812)<1e-14
info=json.loads(Path('q/summary.json').read_text())
info['interface_exclusion_cells']=2
Path('q/summary.json').write_text(json.dumps(info))
assert subprocess.run(['/home/kjhan/miniconda3/bin/python','-IsB','compare.py'],capture_output=True).returncode != 0
info=json.loads(Path('l/summary.json').read_text())
info['interface_exclusion_cells']=2
Path('l/summary.json').write_text(json.dumps(info))
out=json.loads(subprocess.check_output(['/home/kjhan/miniconda3/bin/python','-IsB','compare.py']))
assert out['interface_exclusion_cells']==2
print('PASS: Newtonian and LCDM pairs, matched apertures, signed ratios and interface-exclusion matching')
PY
