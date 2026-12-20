#!/bin/bash
#SBATCH --job-name=rar-g434-local
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_local_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_local_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_local.sbatch)
out=$base/analysis/g434_local_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read existing checkpoint 276 and failed replay. No evolution or dumps. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show results/g434_q276_1793793/checkpoint.sha256 >checkpoint.sha256
sha256sum --strict --status -c checkpoint.sha256
show results/g434_recheck_1794919/sources.sha256 >sources.sha256
sha256sum --strict --status -c sources.sha256
show results/g434_recheck_1794919/observed.json >observed.json
cp "$base/runs/g434_qwork_CnHthPSQ/rank_1.log" .
for f in g434_local g434_qwork lcdm_g205_spatial_refinement_z49;do show "tools/$f.py" >"$f.py";done
cmp g434_qwork.py "$base/runs/g434_qwork_CnHthPSQ/verify.py"
sha256sum *.py rank_1.log observed.json >inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB g434_local.py "$base/runs/qumond_g434_sources_1765640/output_00006/data_00006.h5"
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 sources.sha256 checkpoint.sha256 mesh.json faces.csv history.csv >artifacts.sha256
echo G434_CHECKPOINT_NEIGHBORHOOD_AND_REPLAY_ONLY >COMPLETE
