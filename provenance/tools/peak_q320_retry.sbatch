#!/bin/bash
#SBATCH --job-name=rar-q14-safe320
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=2-00:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_q320_retry_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_q320_retry_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
check=$2
site=${3:-l_PP}
[[ $rev =~ ^[0-9a-f]{40}$ && $check =~ ^[0-9]+$ ]]
test "$SLURM_NTASKS" = 16
source <(git -C "$repo" show "$rev:provenance/tools/peak_q320_site.sh")
root=$base/runs/${prefix}_$SLURM_JOB_ID
receipt=$base/analysis/peak_q320_check_$check
test "$(realpath "$root")" = "$root"
cd "$root"
mkdir recovery
cd recovery
trap 'touch HOLD' ERR
cp "$0" wrapper.sbatch
cmp wrapper.sbatch <(git -C "$repo" show "$rev:provenance/tools/peak_q320_retry.sbatch")
sacct -nXP -j "$previous" --format=JobIDRaw,JobName,State,User >accounting.txt
git -C "$repo" show "$rev:provenance/tools/peak_q320_guard.py" >guard.py
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB guard.py timeout "$old" "$site"
(cd "$receipt";grep -Fxq "$rev" revision.txt;grep -Fxq PEAK_Q320_CHECK_ONLY COMPLETE
 sha256sum --strict --status -c artifacts.sha256 sources.sha256)
cmp "$receipt/site.sh" <(git -C "$repo" show "$rev:provenance/tools/peak_q320_site.sh")
cmp "$receipt/guard.py" guard.py
grep -Fq "$old/inputs.sha256" "$receipt/sources.sha256"
cmp "$receipt/retry.sbatch" wrapper.sbatch
cmp "$receipt/effective.nml" ../effective.nml
cmp ../effective.nml "$old/effective.nml"
for f in "${extra[@]}";do cmp "../$f" "$old/$f";done
grep -Fxq "$SLURM_JOB_ID" ../AUDITED
grep -Fxq "$pin" ../revision.txt
(cd "$old"; sha256sum --strict --status -c "${extra[@]}" inputs.sha256)
test ! -e ../claimed
test ! -e ../COMPLETE
git -C "$repo" show "$pin:$runner" >original.sbatch
cmp original.sbatch "$receipt/original.sbatch"
printf 'job=%s\nwrapper=%s\ncheck=%s\nrunner=%s\npredecessor=%s\n' "$SLURM_JOB_ID" "$rev" "$check" "$pin" "$previous" >origin.txt
sha256sum wrapper.sbatch accounting.txt guard.py original.sbatch origin.txt "$receipt/artifacts.sha256" >launch.sha256
# Keep the archived runner and its own input, log and HDF5 checks intact.
# The runner resolves the new directory using the actual Slurm allocation.
bash "$PWD/original.sbatch" "$pin" "${args[@]}"
grep -Fxq "$marker" ../COMPLETE
sha256sum --strict --status -c launch.sha256
(cd ..;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
echo PEAK_Q320_TIMEOUT_REPLAY_VERIFIED >COMPLETE
