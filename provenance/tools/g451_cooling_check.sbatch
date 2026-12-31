#!/bin/bash
#SBATCH --job-name=rar-g451-cooling-check
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_cooling_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_cooling_check_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
parent_id=$2
[[ $# == 2 && $rev =~ ^[0-9a-f]{40}$ && $parent_id =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 && $SLURM_MEM_PER_NODE == 2048 ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_cooling_check.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
parent=$base/analysis/g451_cooling_reuse_$parent_id
test -f "$parent/FAILED" && test ! -e "$parent/COMPLETE"
read -r original_rev <"$parent/revision.txt"
[[ $original_rev =~ ^[0-9a-f]{40}$ ]]
cmp "$parent/job.sbatch" <(git -C "$repo" show "$original_rev:provenance/tools/g451_cooling_reuse.sbatch")
(cd "$parent"; sha256sum --strict --status -c candidate.sha256 namelists.sha256 parents.sha256 unchanged.sha256)
out=$base/analysis/g451_cooling_check_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
sacct -nP -j "$parent_id" -o JobID,State,Elapsed,ExitCode >accounting.psv
for step in 0 1; do grep -Eq "^$parent_id\\.$step\\|COMPLETED\\|[^|]+\\|0:0$" accounting.psv; done
for arm in baseline reused; do
    snapshot=$parent/$arm/output_00001
    test -d "$snapshot" && test ! -L "$snapshot" && test -s "$snapshot/data_00001.h5"
    grep -Fxq 00001 "$snapshot/COMPLETE"
    grep -Fq 'Run completed' "$parent/$arm/rank_0.log"
done
sha256sum "$parent"/{candidate.sha256,namelists.sha256,parents.sha256,unchanged.sha256,job.sbatch,FAILED} \
    "$parent"/{baseline,reused}/{rank_*.log,output_00001/*} >parents.sha256
printf '%s\n' "Compare the two completed Grammar steps in $parent. This job writes zero snapshots or backups." >policy.txt
for name in check_qumond_cosmo_step check_grafic_zoom_reader; do show "tests/$name.py" >"$name.py"; done
show provenance/tools/g451_cooling_reuse_compare.py >g451_cooling_reuse_compare.py
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_cooling_reuse_compare.py "$parent" >result.json
sha256sum --strict --status -c parents.sha256
du -sb "$parent/baseline/output_00001" "$parent/reused/output_00001" >cleanup.txt
rm -r -- "$parent/baseline/output_00001" "$parent/reused/output_00001"
test ! -e "$parent/baseline/output_00001" && test ! -e "$parent/reused/output_00001"
sha256sum job.sbatch revision.txt accounting.psv parents.sha256 policy.txt *.py result.json cleanup.txt >artifacts.sha256
echo G451_COOLING_REUSE_VERIFIED >COMPLETE
