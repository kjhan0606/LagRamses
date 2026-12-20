#!/bin/bash
#SBATCH --job-name=rar-z49-plan
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z49_plan_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z49_plan_%j.err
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
cmp "$0" <(show tools/peak_z49_plan.sbatch)
out=$base/analysis/peak_z49_plan_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Verify L14 restart schedules using two archived snapshots. No simulation, snapshots or backups. 1 GiB allowance." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
runs=$base/runs
for name in peak_z49_plan peak_z49_leg peak_dual_segment peak_dual_series;do show tools/$name.py >"$name.py";done
show tools/peak_z49_leg.sbatch >runner.sbatch
bash -n runner.sbatch
show results/peak_clock_replay_1790754/summary.json >anchor.json
cp "$runs/peak_zoom_q49_1790789/effective.nml" template.nml
cmp template.nml "$runs/peak_zoom_q49_1790790/effective.nml"
ref=$runs/peak_reference_epoch_1781089
(cd "$ref"
 grep -Fxq 'REFERENCE_EPOCH_VERIFIED q' COMPLETE
 echo "92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  artifacts.sha256" |sha256sum --strict --status -c -
 grep -E '  rank_0.log$' artifacts.sha256 |sha256sum --strict --status -c -)
cp "$ref/rank_0.log" clock.log
sha256sum job.sbatch revision.txt policy.txt *.py anchor.json clock.log template.nml runner.sbatch >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
for site in l_PP q_PP;do
    if [[ $site = l_PP ]];then
        d=peak_calibrated_segment_1789254
        mark=REFERENCE_DUAL_L14_SEGMENT_VERIFIED
        args=()
    else
        d=peak_qpp_segment_1790641
        mark=QPP_SEGMENT_VERIFIED
        args=(--native-cloud)
    fi
    prior=$runs/$d
    (cd "$prior";grep -Fxq "$mark" COMPLETE
     cmp artifacts.sha256 <(show results/$d/artifacts.sha256)
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
    mkdir "$site"
    (cd "$site"
     for f in rank_0.log resume.json series.json output_00001 output_00002 summary.json check_grafic_zoom_reader.py check_qumond_cosmo_step.py;do
        test -e "$prior/$f"
        ln -s "$prior/$f" .
     done
     cp ../peak_dual_{series,segment}.py .
     "$py" -sB peak_dual_segment.py "${args[@]}" >replay.json)
    sha256sum "$prior"/{inputs,artifacts,full}.sha256 >>inputs.sha256
done
"$py" -sB peak_z49_plan.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 summary.json clock.json runner.sbatch *.nml ?_PP/replay.json >artifacts.sha256
echo Z49_PLAN_VERIFIED >COMPLETE
