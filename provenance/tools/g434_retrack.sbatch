#!/bin/bash
#SBATCH --job-name=rar-g434-retrack
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_retrack_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_retrack_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ && ( $mode == sonic || $mode == follow ) ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_retrack.sbatch)
d=$base/analysis/g434_retrack_${SLURM_JOB_ID:?}
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read logs for $mode. Allow 1 GiB. No evolution, dump or backup." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
if [[ $mode == sonic ]];then
    original=$base/runs/g434_q279_sonic_98w2xlzz
    job=1794949
    sha=4edf200be82f97c33df24b502f7c6d93a2379cbd
    steps=4
else
    original=$base/runs/g434_q279_follow_wB3Cd9fk
    job=1795339
    sha=32b5f9242ea714e5de8fbdd3e68c52be07b756c9
    steps=12
fi
py=/home/kjhan/miniconda3/bin/python
(cd "$original"
 grep -Fxq "$job" job_id
 grep -Fxq "$sha" revision.txt
 test -f FAILED; test ! -e COMPLETE
 test -s summary.json; test -s recovery.json
 sha256sum --strict --status -c inputs.sha256
 cmp job.sbatch <(git -C "$repo" show "$sha:provenance/tools/g434_q279_half.sbatch")
 grep -Fq 'Run completed' rank_0.log
 test "$(echo output_*)" = output_00006
 test -L output_00006/data_00006.h5
 test -z "$(compgen -G 'backup_*' || true)")
cp "$base/logs/g434_q279_${mode}_$job.err" original.err
grep -Fq 'assert begins.shape==' original.err
grep -Fq AssertionError original.err
sha256sum "$original"/{rank_*.log,inputs.sha256,job.sbatch,summary.json,recovery.json,revision.txt,job_id,FAILED} >sources.sha256
for i in {0..15};do ln -s "$original/rank_$i.log" .;done
cp "$original"/{reference.json,failure.json,check.py,verify.py,g434_qwork.py,response.csv,effective.nml,placement.txt,dump_policy.txt} .
if [[ $mode == follow ]];then cp "$original/minmod.json" .;fi
mkdir tests
cp "$original"/tests/*.py tests/
show tools/g434_track.py >track.py
sha256sum *.py tests/*.py *.json *.csv *.nml original.err >inputs.sha256
show tools/astra_check_cooling_logs.sh | bash -s -- . 16
if grep -Eiq 'ERROR:|FATAL:|NaN/Inf detected|failed to converge|did not converge|composite .*failed|nonpositive raw|neg(_cells)?= *[1-9]' rank_*.log;then exit 1;fi
env -u LD_LIBRARY_PATH PYTHONPATH="$d/tests" "$py" -Bs "$original/provenance/tools/qumond_g434_sources.py" audit rank_0.log \
    --adaptive --expected-steps "$steps" --timestep-cap .085 --resume-from reference.json >summary.json
env -u LD_LIBRARY_PATH "$py" -IsB verify.py "$mode"
cmp summary.json "$original/summary.json"
cmp recovery.json "$original/recovery.json"
env -u LD_LIBRARY_PATH "$py" -IsB track.py "$mode"
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 sources.sha256 original.err effective.nml placement.txt dump_policy.txt track.py summary.json recovery.json tracked.json >artifacts.sha256
echo "G434_RECHECK_${mode}_$job" >COMPLETE
