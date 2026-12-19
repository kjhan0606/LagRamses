#!/bin/bash
#SBATCH --job-name=rar-parent-coherence
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_coherence_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_coherence_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_coherence.sbatch")
out=$base/analysis/peak_parent_coherence_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
ln -s "$base/initial_conditions/peak_reference_ic_1781020" seed
for f in peak_parent_gravity_gap_1791000/bands.csv peak_linear_compare_1790932/modes.csv \
    peak_linear_compare_1790932/seed_inputs.sha256 peak_linear_epochs_1790915/linear.npz;do
    git -C "$repo" show "$rev:provenance/results/$f" > "${f##*/}"
done
(cd seed;sha256sum --strict --status -c "$out/seed_inputs.sha256")
for f in peak_parent_coherence qumond_parent_spectra lcdm_g434_music_replay;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
sha256sum job.sbatch revision.txt *.py seed_inputs.sha256 linear.npz bands.csv modes.csv >inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_parent_coherence.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt inputs.sha256 job.sbatch coherence.csv >artifacts.sha256
echo PARENT_COHERENCE_VERIFIED >COMPLETE
