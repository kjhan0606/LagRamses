#!/bin/bash
#SBATCH --job-name=rar-z9-diagnose
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_diagnose_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_diagnose_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_diagnose.sbatch)
out=$base/analysis/peak_z9_diagnose_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo 'Read-only comparison of 1795165 with failed 1797701. No certification, evolution or dumps.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
ln -s "$base/runs/peak_z9_wide_parent9_82MvtRxJ" q
ln -s "$base/runs/peak_z9_wide_parent9_half_crUBsdBa" failed
(cd q
 grep -Fxq 'PARENT_Z9_VERIFIED q' COMPLETE
 grep -Fxq 1795165 jobid.txt
 cmp artifacts.sha256 <(show results/peak_z9_wide_1795165/artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
(cd failed
 grep -Fxq 1797701 jobid.txt
 grep -Fxq d43fb470c5f1e86c12a7c6ba7ea6266b9bed6aac revision.txt
 test -f FAILED && test ! -e COMPLETE || exit 2
 grep -Fxq 00001 output_00001/COMPLETE
 grep -Eq '^nstep_coarse= +2896$' output_00001/info_00001.txt
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_z9_wide.sbatch")
 cmp audit.py <(show tools/peak_z9_audit.py)
 sha256sum --strict --status -c staged.sha256 inputs.sha256)
cmp q/ramses_final3d failed/ramses_final3d
cmp q/selection.json failed/selection.json
test q/ic8 -ef failed/ic8
sed 's/^ nstepmax=1500$/ nstepmax=3000/' q/effective.nml |cmp - failed/effective.nml
show results/peak_z9_peaks_1797720/catalogue.npz >prior.npz
for name in peak_z9_diagnose peak_z9_peaks peak_z9_flow lcdm_g205_spatial_refinement_z49 ramses_snapshot_units; do
    show tools/$name.py >"$name.py"
done
sha256sum job.sbatch policy.txt revision.txt *.py prior.npz q/{logs,artifacts}.sha256 \
    failed/{inputs.sha256,precision.json,rank_*.log,FAILED} failed/output_00001/{COMPLETE,info_00001.txt,data_00001.h5} >inputs.sha256
# Reproduce the failure in private scratch, without altering the prior run or any threshold.
mkdir replay
py=/home/kjhan/miniconda3/bin/python
(cd replay
 ln -s ../failed/rank_*.log .
 export PYTHONPATH="$out/failed:$out/failed/tests:$out/failed/provenance/tools"
 if "$py" -sB ../failed/audit.py parent9_half wide >stdout.log 2>stderr.log; then exit 3; fi
 grep -Fq 'assert not thermal_failures and not nonpositive' stderr.log
 grep -Fq 'AssertionError: ([' stderr.log
 cmp precision.json ../failed/precision.json)
"$py" -sB peak_z9_diagnose.py
sha256sum --strict --status -c inputs.sha256
test ! -e failed/COMPLETE
sha256sum inputs.sha256 revision.txt job.sbatch policy.txt diagnostic.{json,npz} replay/{stderr.log,precision.json} >artifacts.sha256
echo 'QUARANTINED_DIAGNOSTIC_ONLY 1797701 FAILED' >DIAGNOSTIC
