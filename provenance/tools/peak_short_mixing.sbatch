#!/bin/bash
#SBATCH --job-name=rar-short-mixing
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_mixing_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_mixing_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
[[ $rev =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(show tools/peak_short_mixing.sbatch)
out=$base/analysis/peak_short_mixing_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Initial periodic force only. No evolution, snapshots or backups. 1 GiB disk allowance.' >policy.txt
show tools/peak_short_mixing.py >mix.py
show tools/peak_uniform_force.py >peak_uniform_force.py
show results/peak_short_law_1794887/initial_force.csv >reference.csv
show results/peak_short_ic_1794801/fields.json >audit.json
for d in peak_reference_gate_1781075 peak_short_1794801_q_gate;do
    cmp "$base/runs/$d/artifacts.sha256" <(show results/$d/artifacts.sha256)
    (cd "$base/runs/$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum "$base/runs/$d"/{artifacts.sha256,inputs.sha256,rank_0.log} >>inputs.sha256
done
ln -s "$base/runs/peak_reference_gate_1781075/ic8" full
ln -s "$base/runs/peak_short_1794801_q_gate/ic8" cut
sha256sum {full,cut}/ic_{deltab,velb{x,y,z}} *.py reference.csv audit.json job.sbatch revision.txt policy.txt >>inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB mix.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum mix.py peak_uniform_force.py job.sbatch inputs.sha256 revision.txt policy.txt reference.csv progress.txt checks.json response.csv convergence.csv >artifacts.sha256
echo PEAK_SHORT_MIXING_VERIFIED >COMPLETE
