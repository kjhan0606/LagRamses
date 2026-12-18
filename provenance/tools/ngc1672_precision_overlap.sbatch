#!/bin/bash
#SBATCH --job-name=rar-1672-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_precision_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_precision_overlap_%j.err
set -Eeuo pipefail
module purge
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/ngc1672_precision_overlap_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ngc1672_precision_overlap.sbatch")
git -C "$repo" show "$1:provenance/tools/ngc1672_precision.py" > precision.py
src=/gpfs/kjhan/RAR_QUMOND/analysis/ngc1672_continuous_1777350
(cd "$src";grep -Fxq NGC1672_CONTINUOUS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$src/bounds.csv" original.csv
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB - <<'PY'
import csv, json, subprocess
with open('original.csv', newline='') as f:
    rd=csv.DictReader(f)
    fields=rd.fieldnames
    rows=list(rd)
# Exercise zero overlap, a positive gap, and a negative gap of identical size.
for j,(lo,hi) in enumerate(((-.001,.001),(.001,.002),(-.002,-.001))):
    rows[j]['min_gap_lower']=lo
    rows[j]['max_gap_upper']=hi
with open('bounds.csv','w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=fields);wr.writeheader();wr.writerows(rows)
result=json.loads(subprocess.check_output(['/home/kjhan/miniconda3/bin/python','-IsB','precision.py']))
for row in rows[:3]:
    key=row['geometry']+'_'+row['grid']
    for group in result['groups'][key]:
        case=next(c for c in group['cases'] if c['case']==row['case'])
        if float(row['min_gap_lower'])<0<float(row['max_gap_upper']):
            assert case['max_equal_velocity_sigma_kms']==0
        else:
            assert case['max_equal_velocity_sigma_kms']>0
print('PASS: overlapping, positive and negative intervals')
PY
