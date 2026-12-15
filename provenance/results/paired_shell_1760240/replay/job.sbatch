#!/bin/bash
#SBATCH --job-name=rar-modes-15
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_replay15_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_replay15_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_replay15.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
out=$base/analysis/paired_replay15_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
for job in paired_shell_check_1760240 paired_harmonics_1760189; do
   src="$base/analysis/$job"
   if [[ "$job" == paired_shell_check_1760240 ]];then
      hash=b5f2669f5141755dcb18fb6e5a6d013ff7f5f6dc3302a2959ce3ea6b7d209f64
      marker=SHELL_CHECK_COMPLETE
   else
      hash=4ea329cfe46e2bd6194e0b2c1d19fa99b36b47e32cf87f142a937895b773022d
      marker=HARMONICS_COMPLETE
   fi
   (cd "$src"
    grep -Fxq "$marker" COMPLETE
    echo "$hash  artifacts.sha256" |sha256sum -c --status
    sha256sum -c --status artifacts.sha256 inputs.sha256 parents.sha256)
   if [[ "$job" == paired_shell_check_1760240 ]];then
      cp "$src"/{endpoint.csv,extended_32.npz,extended_64.npz} .
   else
      cp "$src"/{dense_32.npz,dense_64.npz,clock.json} .
   fi
done
git -C "$repo" show "$rev:provenance/tools/paired_replay15.py" > paired_replay15.py
git -C "$repo" show "$rev:provenance/tools/paired_mode_reference.py" |sed -e 's/^def predict(rho,clock,m):/def predict(rho,clock,m,cutoff=7):/' -e 's/(k2<=49)/(k2<=cutoff**2)/' > paired_mode_reference.py
grep -Fq 'k2<=cutoff**2' paired_mode_reference.py
sha256sum job.sbatch revision.txt *.py *.npz endpoint.csv clock.json > inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1
/home/kjhan/miniconda3/bin/python -EB paired_replay15.py > replay.log
grep -Fq 'Reproduced 16 vector comparisons' replay.log
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 replay.log extra.csv > artifacts.sha256
echo VERIFIED > COMPLETE
