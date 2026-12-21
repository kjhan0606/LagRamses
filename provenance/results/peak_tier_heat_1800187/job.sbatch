#!/bin/bash
#SBATCH --job-name=rar-tier-heat
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_heat_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_heat_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_tier_heat.sbatch)
out=$base/analysis/peak_tier_heat_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_tier_control_2026-12-21.md >plan.md
echo "One pair of existing cooling logs. No evolution, snapshots or backups. 512 MiB allowance." >policy.txt
show tools/peak_tier_heat.py >task.py
for name in check_qumond_cosmo_step check_grafic_zoom_reader;do
    git -C "$repo" show "$rev:tests/$name.py" >"$name.py"
done
case $2 in
11)
    ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_q_eHiXlFS2 q
    ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_l_IaTAruAv l
    qid=1800127;lid=1800128 ;;
14)
    ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_q_61Q0Md8Q q
    ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_l_JOpyT2iy l
    qid=1800082;lid=1800180 ;;
*) exit 2 ;;
esac
for b in q l;do
    id=$qid;if [[ $b == l ]];then id=$lid;fi
    (cd "$b";test ! -e FAILED;grep -Fxq "$id" jobid.txt;grep -Fxq "TIER_STEP_VERIFIED $b" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 logs.sha256)
    if [[ $id == 1800180 ]];then
        grep -Fxq a93e46235830011da0844366c80071cc7d0bdc06 l/revision.txt
        cmp l/runner.sh <(git -C "$repo" show "$(cat l/revision.txt):provenance/tools/peak_tier_first.sh")
    else
        cmp "$b/artifacts.sha256" <(show "results/peak_tier_first_${b}_$id/artifacts.sha256")
    fi
done
sha256sum job.sbatch revision.txt policy.txt plan.md *.py {q,l}/{artifacts,logs}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py "$2" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt plan.md policy.txt inputs.sha256 summary.json >artifacts.sha256
echo "TIER_COOLING_MEASURED $2" >COMPLETE
