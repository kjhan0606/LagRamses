#!/bin/bash
#SBATCH --job-name=rar-case-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_case_test_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_case_test_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/ic1954_case_test_$SLURM_JOB_ID
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ic1954_case_test.sbatch")
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
parent=provenance/results/ic1954_blind_1775038/predictions
git -C "$repo" archive "$rev" provenance/tools "$parent" | tar xf -
ln -s "$parent" predictions
export OPENBLAS_NUM_THREADS=1
PYTHONPATH="$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB - <<'PY'
from pathlib import Path
from ic1954_blind import save_case
import csv
bank={}
for p in sorted(Path('predictions').glob('*.csv')):
    with p.open() as f:
        for r in csv.DictReader(f):
            key=tuple((k,r[k]) for k in ('origin','geometry','mesh','co_factor'))
            bank.setdefault(key,{}).setdefault(p.name,[]).append(r)
assert len(bank)==20
out=Path('predictions_cases')
for i,(key,tables) in enumerate(bank.items(),1):
    assert len(tables)==3
    save_case(out,i,dict(key),tables)
try:
    save_case(out,21,dict(key,origin='invalid'),tables)
except ValueError:
    assert not (out/'case_021').exists()
else:
    raise AssertionError('mixed case accepted')
PY
for d in predictions_cases/case_*;do
    (cd "$d";sha256sum --strict --status -c case.sha256)
done
for table in predictions_cases/case_001/*.csv;do
    name=${table##*/}
    { head -n1 "$table";tail -q -n+2 predictions_cases/case_*/"$name"; } | cmp - "predictions/$name"
done
sha256sum predictions_cases/case_*/case.sha256 predictions/*.csv > inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 > artifacts.sha256
echo CASE_REPLAY_VERIFIED > COMPLETE
