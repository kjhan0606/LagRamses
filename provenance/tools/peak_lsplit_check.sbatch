#!/bin/bash
#SBATCH --job-name=rar-l14-clock
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_lsplit_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_lsplit_check_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_lsplit_check.sbatch)
out=$base/analysis/peak_lsplit_check_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Check the LCDM epoch, previous output and proposed namelist. No simulation, new snapshots or backups.' >policy.txt
show tools/peak_calibrated_lsegment.sbatch >runner.sbatch
show results/peak_clock_replay_1790754/summary.json >clock.json
first=$base/runs/peak_calibrated_lsegment_1782492
prior=$base/runs/peak_pilot_l14_1775743_l
(cd "$first"
 grep -Fxq LCDM_REFERENCE_SEGMENT_VERIFIED COMPLETE
 cmp artifacts.sha256 <(show results/peak_calibrated_lsegment_1782492/artifacts.sha256)
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cmp "$first/ramses_final3d" "$prior/ramses_final3d"
cmp "$first/calibrated.sha256" "$base/runs/peak_ledger_run_1781289/calibrated.sha256"
cmp "$prior/effective.nml" <(show results/peak_pilot_l14_1775743_l/effective.nml)
cp "$first/epoch.txt" first_epoch.txt
for name in peak_zoom_lepoch peak_eint_gate lcdm_g434_metal_pair;do
    show tools/$name.py >"$name.py"
done
sha256sum revision.txt job.sbatch policy.txt runner.sbatch clock.json first_epoch.txt *.py "$first"/{inputs,artifacts}.sha256 "$prior/effective.nml" >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
(cd "$first"; "$py" -sB "$out/peak_zoom_lepoch.py" "$(cat epoch.txt)") >replay.json
cmp replay.json "$first/summary.json"
# Extract only the epoch and namelist checks from the exact submitted runner.
sed -n '/^\/home\/kjhan\/miniconda3\/bin\/python -IsB - "\$measured"/,/^grep -Fq .*feedback_mode/p' runner.sbatch >verify.sh
grep -q '^grep -Fq .*feedback_mode' verify.sh
if grep -Eq 'srun|sbatch|ramses_final3d' verify.sh; then exit 1; fi
step=320
producer=1796621
first_a=0.01169987779057891
measured=0.01387312356273937
sed -e 's/^  nstepmax=160$/  nstepmax=320/' -e "s/^  aout=.*/  aout=$measured/" "$first/effective.nml" >effective.nml
sha256sum effective.nml >approved.sha256
( source ./verify.sh )
cmp effective.nml candidate.nml
# Test the actual Python time check with a wrong output and a mismatched parent.
sed -n '/^import math,sys$/,/^PY$/p' verify.sh |sed '$d' >epoch_check.py
for args in '0.01271717365816185 0.01169987779057891' '0.01387312356273937 0.0118'; do
    if "$py" -IsB epoch_check.py $args 320 2>rejection.txt; then exit 1; fi
    grep -Fxq AssertionError rejection.txt
done
sha256sum --strict --status -c inputs.sha256 approved.sha256
sha256sum revision.txt job.sbatch policy.txt inputs.sha256 runner.sbatch verify.sh epoch_check.py epoch.txt replay.json clock.json effective.nml >artifacts.sha256
echo LCDM_SPLIT_SCHEDULE_VERIFIED >COMPLETE
