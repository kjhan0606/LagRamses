#!/bin/bash
#SBATCH --job-name=rar-gas-eint-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_baryon_eint_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_baryon_eint_audit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
script=provenance/tools/peak_baryon_eint_audit.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$script")
root=$base/analysis/peak_baryon_eint_audit_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
git -C "$repo" show "$rev:provenance/tools/peak_baryon_eint_audit.py" > audit.py
cp "$0" job.sbatch
echo "$rev" > revision.txt
for pair in q:qepoch_minmod_1774530 qfine:qepoch_minmod_fine_1776009 n:nepoch_minmod_1774584; do
    name=${pair%:*}
    ln -s "$base/runs/peak_parent_${pair#*:}" "$name"
    (cd "$name"; grep -Eq '^(Q|N)100_EPOCH_VERIFIED$' COMPLETE
        grep -E '  (rank_[0-9]+\.log|summary\.json|executable_revisions\.txt)$' artifacts.sha256 > "$root/$name.sha256"
        test "$(wc -l < "$root/$name.sha256")" -eq 18
        sha256sum --strict --status -c "$root/$name.sha256")
done
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE \
    /home/kjhan/miniconda3/bin/python -sB audit.py > summary.json
sha256sum audit.py job.sbatch revision.txt {q,qfine,n}.sha256 summary.json > artifacts.sha256
echo BARYON_EINT_AUDIT_COMPLETED > COMPLETE
