#!/bin/bash
#SBATCH --job-name=rar-g434-local-force
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_local_force_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_local_force_%j.err
set -Eeuo pipefail
umask 077
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
out=$base/analysis/g434_local_force_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
cmp job.sbatch <(show tools/g434_matched_kicks.sbatch)
echo "$rev" >revision.txt
show tools/g434_matched_kicks.py >measure.py
show tools/g434_qwork.py >g434_qwork.py
audit=$base/analysis/g434_patch_audit_1797421
ln -s "$base/runs/g434_q279_expansion_zhyAOKBn" cold
ln -s "$base/runs/g434_q279_expansion_2I00OCZw" warm
show results/g434_guess_compare_1797601/inputs.sha256 | grep -E ' (.+/)(sources|artifacts).sha256$' >parents.sha256
sha256sum --strict --status -c parents.sha256
test "$(cat cold/job_id)" = 1796115
test "$(cat warm/job_id)" = 1797575
cmp cold/effective.nml warm/effective.nml
cmp cold/g434_qwork.py warm/g434_qwork.py
cmp cold/g434_qwork.py g434_qwork.py
grep -E '/rank_[0-9]+.log$' "$audit/sources.sha256" >cold.sha256
grep -E '  rank_[0-9]+.log$' warm/artifacts.sha256 >warm.sha256
test "$(wc -l <cold.sha256)" = 16
test "$(wc -l <warm.sha256)" = 16
sha256sum --strict --status -c cold.sha256
(cd warm && sha256sum --strict --status -c "$out/warm.sha256")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB measure.py >summary.json
sha256sum job.sbatch revision.txt *.py {cold,warm,parents}.sha256 matched.csv summary.json >artifacts.sha256
echo G434_MATCHED_ACCELERATIONS_MEASURED >COMPLETE
