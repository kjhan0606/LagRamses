#!/bin/bash
#SBATCH --job-name=rar-tag-arrival
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/tag_arrival_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/tag_arrival_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
parent=/gpfs/kjhan/RAR_QUMOND/runs/peak_origin9_q_oSa72QFt
out=/gpfs/kjhan/RAR_QUMOND/analysis/tag_arrival_${SLURM_JOB_ID:?}
rev=${1:?Supply revision}
src=provenance/tools
res=provenance/results/peak_origin9_q_1798055
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$src/peak_tag_arrival.sbatch")
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" "$src"/{peak_tag_arrival,lcdm_g205_spatial_refinement_z49}.py "$res"/{logs.sha256,summary.json,COMPLETE} | tar -xf -
cmp "$res"/summary.json "$parent/summary.json"
cmp "$res"/COMPLETE "$parent/COMPLETE"
test ! -e "$parent/FAILED"
rg '  output_00001/data_00001.h5$' "$res/logs.sha256" > snapshot.sha256
(cd "$parent"; sha256sum -c --status "$out/snapshot.sha256")
sha256sum "$src"/*.py "$res"/* snapshot.sha256 > inputs.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun /home/kjhan/miniconda3/bin/python -EsB "$src/peak_tag_arrival.py" "$parent"
sha256sum -c --status inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 sectors.csv snapshot.sha256 > artifacts.sha256
echo COMPLETE > COMPLETE
