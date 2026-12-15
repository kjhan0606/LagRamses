#!/bin/bash
#SBATCH --job-name=rar-mhg-nframes
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_nframes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_nframes_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/mhongoose_nframes.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/mhongoose_nframes_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/mhongoose_nfield_1752801 | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
p=provenance/results/mhongoose_nfield_1752801
for i in {0..5}; do
    grep -Fxq MHONGOOSE_NFIELD_COMPLETE "$p/$i/COMPLETE"
    grep -Fxq 4db0d0d8a4eeaebdb5e0c9b123c8187a924ef1d5 "$p/$i/revision.txt"
    (cd "$p/$i" && sha256sum -c --status artifacts.sha256)
    sha256sum "$p/$i/artifacts.sha256" >> parents.sha256
done
env -u LD_LIBRARY_PATH "$py" -B provenance/tools/test_mhongoose_frames.py
env -u LD_LIBRARY_PATH "$py" -B provenance/tools/test_mhongoose_nframes.py
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/mhongoose_nframes.py "$p" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo MHONGOOSE_NFRAMES_COMPLETE > COMPLETE
