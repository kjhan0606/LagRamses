#!/bin/bash
#SBATCH --job-name=rar-ngc1744-joint
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_joint_score_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_joint_score_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
[[ $# == 4 && $2 =~ ^[0-9]+$ && $3 =~ ^[0-9]+$ && $4 =~ ^[0-9]+$ ]]
sky=$base/ngc1744_sky_$2
nominal=$base/ngc1744_centres_$3
grid=$base/ngc1744_centre_grids_$4
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1744_joint_score.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/ngc1744_joint_score_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Optimize a separate three-model score at fixed apertures, then freeze the score on two grids. No observed velocities or snapshots.' "free_bytes=$free" > output_policy.txt
grep -Fxq NGC1744_SKY_COMPLETE "$sky/COMPLETE"
grep -Fxq NGC1744_CENTRES_COMPLETE "$nominal/COMPLETE"
grep -Fxq NGC1744_CENTRE_GRIDS_COMPLETE "$grid/COMPLETE"
cmp "$sky/parents.sha256" "$nominal/parents.sha256"
sha256sum "$nominal/artifacts.sha256" | grep -Fxf - "$grid/parents.sha256"
for run in "$sky" "$nominal" "$grid"; do
    cmp "$nominal/revision.txt" "$run/revision.txt"
    test ! -e "$run/FAILED"
    (cd "$run"; sha256sum -c --status parents.sha256; sha256sum -c --status artifacts.sha256)
    sha256sum "$run"/{revision.txt,parents.sha256,artifacts.sha256} >> parents.sha256
done
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
cp "$0" job.sbatch
sha256sum revision.txt job.sbatch output_policy.txt parents.sha256 provenance/tools/ngc1744_joint_score.py > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$root/mpl"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ngc1744_grid_transfer.py \
    --include-unrestricted "$sky/products" "$nominal/products" "$grid/products" > transfer.json
cmp transfer.json "$base/ngc1744_grid_transfer_1751545/transfer.json"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ngc1744_joint_score.py \
    "$sky/products" "$grid/products" > joint.json
sha256sum -c --status parents.sha256
sha256sum -c --status inputs.sha256
sha256sum transfer.json joint.json > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo NGC1744_JOINT_SCORE_COMPLETE > COMPLETE
