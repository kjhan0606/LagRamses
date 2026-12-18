#!/bin/bash
#SBATCH --job-name=rar-g434-cont-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_g434_continue_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_g434_continue_audit_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
run=$2
[[ "$run" =~ ^[0-9]+$ ]]
root=$base/runs/astra_g434_continue_$run
repeat=$base/runs/astra_g434_recovery_preflight_$run
py=/home/kjhan/miniconda3/bin/python
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_g434_continue_audit.sbatch")
out=$base/analysis/astra_g434_continue_audit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$root" > source.txt
cmp "$root/job.sbatch" <(git -C "$repo" show "$rev:provenance/tools/astra_g434_continue_run.sbatch")
cmp revision.txt "$root/revision.txt"
if [[ -f "$root/SKIPPED" ]]; then
    (cd "$root";sha256sum --strict --status -c skipped.sha256)
    cp "$root/SKIPPED" .
    sha256sum job.sbatch revision.txt source.txt SKIPPED > skipped.sha256
    exit 0
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
module purge
git -C "$repo" show "$rev:provenance/tools/astra_g434_continue_check.py" > check.py
cmp check.py "$root/check.py"
git -C "$repo" archive adb3e0b9 -- tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py provenance/tools/qumond_g434_sources.py | tar xf -
(cd "$root";sha256sum --strict --status -c inputs.sha256)
(cd "$repeat";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
du -sb "$repeat" "$root" "$root"/output_* > usage.txt
# Validate physical disk use independently of linked restart inputs.
test "$(( $(du -sb "$repeat"|cut -f1) + $(du -sb "$root"|cut -f1) ))" -lt $((52*1024**3))
for d in "$root"/output_*; do test "$(du -sb "$d"|cut -f1)" -le $((24*1024**3));done
for i in {0..15};do test -s "$root/rank_$i.log";done
awk '/^MPI rank / {print $3,$5}' "$root"/rank_*.log |sort -n > placement.txt
cmp placement.txt "$root/approved_placement.txt"
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- "$root" 16
if grep -Eiq 'ERROR:|FATAL:|NaN/Inf detected|failed to converge|did not converge|Native composite .*failed|neg_cells= *[1-9]' "$root"/rank_*.log;then exit 1;fi
"$py" -IsB check.py audit "$root"
status=$("$py" -IsB -c 'import json;print(json.load(open("result.json"))["status"])')
"$py" -IsB -c 'import json;[print(x["sha256"]+"  "+x["file"]) for x in json.load(open("result.json"))["snapshots"]]' > checkpoint.sha256
if [[ -s checkpoint.sha256 ]];then sha256sum --strict --status -c checkpoint.sha256; fi
sha256sum job.sbatch revision.txt source.txt check.py tests/*.py provenance/tools/*.py *.json placement.txt usage.txt checkpoint.sha256 \
    "$root"/{inputs.sha256,rank_*.log,output_*/COMPLETE} > artifacts.sha256
case "$status" in
    target) echo G434_PILOT_TARGET_VERIFIED > COMPLETE ;;
    segment) echo G434_PILOT_SEGMENT_VERIFIED > COMPLETE ;;
    candidate_requires_restart_test|no_complete_checkpoint) echo "$status" > INCOMPLETE ;;
    *) exit 1 ;;
esac
