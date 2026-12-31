#!/bin/bash
#SBATCH --job-name=rar-g451-resources
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_resources_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_resources_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ && ( $mode == history || $mode == z39 ) ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_resources.sbatch)
out=$base/analysis/g451_resources_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_budget.py zoom_checkpoint_outlook.py g451_resources.py test_g451_resources.py g451_resume.sbatch; do
    show "$f" >"$f"
done
bash -n g451_resume.sbatch
runs=(resume_l_1802556 resume_q_1802555 extend_l_1804770 extend_q_1804769 step621_q_1804835)
if [[ $mode == z39 ]]; then runs+=(step621_l_1804836 z39_l_1804895 z39_q_1907888); fi
ids=(1801899 1801900)
for name in "${runs[@]}"; do
    ids+=("${name##*_}")
    dir=$base/runs/g451_$name
    (cd "$dir"
     sha256sum --strict --status -c artifacts.sha256
     grep -Fxq "$(sha256sum rank_0.log)" logs.sha256
     grep -Fxq "$(sha256sum effective.nml)" inputs.sha256
     grep -E '  output_[0-9]+/info_[0-9]+[.]txt$' checkpoint.sha256 | sha256sum --strict --status -c -)
    sha256sum "$dir"/{COMPLETE,artifacts.sha256,logs.sha256,checkpoint.sha256,summary.json,policy.json} >>parents.sha256
done
sacct -P --units=K -j "$(IFS=,; echo "${ids[*]}")" -o JobID,State,ExitCode,ElapsedRaw,AllocCPUS,NTasks,MaxRSS,MaxRSSTask,ReqMem >rss.psv
sha256sum job.sbatch revision.txt *.py g451_resume.sbatch parents.sha256 rss.psv >inputs.sha256
export TMPDIR=$out
python=/home/kjhan/miniconda3/bin/python
"$python" -sB test_g451_resources.py -v >tests.log 2>&1
"$python" -sB g451_resources.py "$mode" >resources.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 rss.psv tests.log resources.json >artifacts.sha256
echo "G451_RESOURCES_VERIFIED $mode" >COMPLETE
