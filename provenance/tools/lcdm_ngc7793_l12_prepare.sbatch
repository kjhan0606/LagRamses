#!/bin/bash
#SBATCH --job-name=rar-7793-l12-prepare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc7793_l12_prepare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc7793_l12_prepare_%j.err
set -euo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/lcdm_ngc7793_l12_prepare.sbatch")
trace=$base/analysis/lcdm_ngc7793_shared_anchor_trace_1768651
prior=$base/initial_conditions/lcdm_photometric_l12_inputs_1578517
(cd "$trace" && test -f COMPLETE && sha256sum -c results.sha256 --status)
(cd "$prior" && test -f COMPLETE && sha256sum -c inputs.sha256 --status && sha256sum -c results.sha256 --status)
out=$base/initial_conditions/lcdm_ngc7793_l12_prepare_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$trace"/{candidate_traces.npz,summary.json,shortlist.csv,points_g487.txt,points_g503.txt,results.sha256} .
mv results.sha256 trace_results.sha256
cp "$prior"/{base_l11.conf,parent_transfer.dat,inputs.sha256,results.sha256} .
mv inputs.sha256 prior_inputs.sha256
mv results.sha256 prior_results.sha256
mkdir 100 200
cp "$prior/100/transfer_z49.dat" 100/
cp "$prior/200/transfer_z49.dat" 200/
git -C "$repo" show "$rev:provenance/tools/lcdm_photometric_zoom_l12_inputs.py" > prepare.py
cp "$0" job.sbatch
printf '%s\n' "$rev" > code_revision.txt
printf 'purpose=prepare_MUSIC_configurations_and_point_lists_only\nnew_ic_fields=0\nnew_ramses_snapshots=0\n' > output_policy.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python3 - <<'PY'
import csv
import json
from pathlib import Path
import numpy as np

trace = json.loads(Path('summary.json').read_text())
assert trace['parent_IC_grid'] == [256, 256, 256]
with Path('shortlist.csv').open(newline='') as f:
    rows = list(csv.DictReader(f))
assert {int(r['group_id']) for r in rows if r['passes_screen'] == 'True'} == {487, 498, 503}
selected = next(r for r in rows if r['group_id'] == '498')
assert not selected['point_file']
with np.load('candidate_traces.npz', allow_pickle=False) as z:
    cells = z['g498_r3_cell_xyz']
    ids2, ids3 = z['g498_r2_ids'], z['g498_r3_ids']
    assert cells.dtype == np.uint8 and cells.shape == (int(selected['trace_r3_count']), 3)
    assert len(np.unique(cells, axis=0)) == len(cells) == len(ids3)
    assert np.isin(ids2, ids3).all()
    np.savetxt('points_g498.txt', (cells.astype(float) + .5) / 256, fmt='%.12f')
    np.testing.assert_array_equal(np.floor(np.loadtxt('points_g498.txt') * 256).astype(int), cells)
selected['point_file'] = 'points_g498.txt'
with Path('shortlist.csv').open('w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
PY
/home/kjhan/miniconda3/bin/python3 prepare.py
sha256sum job.sbatch code_revision.txt output_policy.txt prepare.py trace_results.sha256 prior_inputs.sha256 prior_results.sha256 summary.json shortlist.csv points_g*.txt base_l11.conf parent_transfer.dat 100/transfer_z49.dat 200/transfer_z49.dat > inputs.sha256
sha256sum g*/points.txt g*/music.conf preparation.json transfer_checks.csv > results.sha256
sha256sum -c inputs.sha256 --status
sha256sum -c results.sha256 --status
touch COMPLETE
