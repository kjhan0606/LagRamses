#!/bin/bash
#SBATCH --job-name=rar-g451-fixed-stage
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_same_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_same_%j.err
# Read-only parent checks and deck preparation. No hydro jobs are submitted.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
z=$2
l=$3
q=$4
pair=$5
[[ $# == 5 && $rev =~ ^[0-9a-f]{40}$ && $z =~ ^(39|29|24|19|14|9)$ ]]
for job in "$l" "$q" "$pair";do [[ $job =~ ^[1-9][0-9]*$ ]];done
[[ $l != "$q" && $l != "$pair" && $q != "$pair" ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_same.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_same_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in g451_same g451_budget g451_population g451_live_header g451_rank_epoch \
        g451_writer g451_resources peak_qpp_p3_epoch zoom_checkpoint_outlook;do
    show "$name.py" >"$name.py"
done
show zoom_hydro_runtime.sh >zoom_hydro_runtime.sh
src=$base/analysis/g451_pair_update_$pair
(cd "$src";grep -Fxq "G451_PAIR_VERIFIED z$z" COMPLETE
 sha256sum --strict --status -c artifacts.sha256 sources.sha256)
sha256sum "$src"/{artifacts.sha256,sources.sha256,report.json,snapshots.txt} >parents.sha256
for m in l q;do
    d=$base/runs/g451_z${z}_${m}_${!m}
    (cd "$d";test ! -e FAILED;grep -Fxq "G451_Z${z}_VERIFIED $m" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256 checkpoint.sha256)
    sha256sum "$d"/{artifacts.sha256,inputs.sha256,checkpoint.sha256,logs.sha256} >>parents.sha256
done
sacct -P --units=K -j "$l,$q" -o JobID,JobIDRaw,State,ExitCode,ElapsedRaw,AllocCPUS,NTasks,MaxRSS,ReqMem >rss.psv
sha256sum job.sbatch revision.txt parents.sha256 rss.psv *.py *.sh >inputs.sha256
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_same.py "$z" "$l" "$q" "$src" >plan.json
cat plan.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 rss.psv inputs.sha256 plan.json {l,q}/effective.nml >artifacts.sha256
echo G451_SAME_STAGED_ONLY >COMPLETE
