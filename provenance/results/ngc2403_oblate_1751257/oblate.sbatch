#!/bin/bash
#SBATCH --job-name=rar-fr02-oblate
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_oblate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_oblate_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $1 =~ ^[a-f0-9]{40}$ && $2 =~ ^[0-9]+$ && $3 =~ ^[a-f0-9]{64}$ ]]
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ngc2403_oblate.sbatch")
parent=$base/analysis/ngc2403_vertical_grids_$2
root=$base/analysis/ngc2403_oblate_$SLURM_JOB_ID
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 134217728
mkdir "$root"
cd "$root"
trap 'if [[ ! -f COMPLETE ]]; then touch FAILED; fi' EXIT
grep -Fxq NGC2403_VERTICAL_GRIDS_COMPLETE "$parent/COMPLETE"
test ! -e "$parent/FAILED"
cp "$parent"/{grids_ml05.json,grids_ml07.json,artifacts.sha256,job.sbatch,inputs.sha256,revision.txt,output_policy.txt} .
echo "$3  artifacts.sha256" | sha256sum -c --status
sha256sum -c --status artifacts.sha256
git -C "$repo" archive "$1" provenance/tools/ngc2403_oblate.py provenance/results/ngc2403_vertical_cuts_1751246/{cuts.json,cuts.sha256} | tar -x
(cd provenance/results/ngc2403_vertical_cuts_1751246 && grep "  cuts.json$" cuts.sha256 | sha256sum -c --status)
cp provenance/results/ngc2403_vertical_cuts_1751246/cuts.json reference.json
printf 'runner=%s\nparent=%s\nmanifest=%s\nfree_bytes=%s\nstatic fits only, zero dumps or backups\n' "$1" "$2" "$3" "$free" > provenance.txt
cp "$0" oblate.sbatch
export MPLCONFIGDIR="$root/mpl" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ngc2403_oblate.py > oblate.json
sha256sum -c --status artifacts.sha256
sha256sum oblate.json provenance.txt oblate.sbatch > oblate.sha256
echo NGC2403_OBLATE_COMPLETE > COMPLETE
