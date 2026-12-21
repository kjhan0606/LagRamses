#!/bin/bash
#SBATCH --job-name=rar-affine320
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_affine320_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_affine320_%j.err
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
cmp "$0" <(show tools/peak_affine320.sbatch)
out=$base/analysis/peak_affine320_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_growth_affine_plan_2026-12-21.md >plan.md
show results/peak_growth_affine_1799864/summary.json >prior.json
echo 'q_PP steps 160 and 320, Q and N. No additional evolution or dumps. 512 MiB allowance.' >policy.txt
source <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_320_source.sh") "${2:-original}" q
ln -s "$base/runs/$q_run" q
ln -s "$base/runs/peak_n320_Hw7fIEZA" n
grep -Fxq QPP_320_VERIFIED q/COMPLETE
grep -Fxq 'NEWTON_STEP320_VERIFIED q_PP' n/COMPLETE
grep -Fxq 1791920 n/jobid.txt
grep -Fxq bef4d6ce61f190be113a4f08f130d8b6c11ff272 q/revision.txt
grep -Fxq 5e83fe1b6f5493746c92084de188ead68e5c7b09 n/revision.txt
echo "729664f6d5aa32adcc5b447f3f11edb04ebe4029ea7bffe3631c8836621b64da  n/artifacts.sha256"|sha256sum --strict --status -c -
test q/output_00002 -ef "$base/runs/peak_qpp_segment_1790641/output_00002"
test n/output_00001 -ef "$base/runs/peak_n160_1790674/output_00001"
cmp q/site.json <(show results/peak_qpp_zoom_1790373/summary.json)
cmp q/ramses_final3d n/ramses_final3d
for d in q n;do
    (cd "$d";test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
done
for d in peak_qpp_segment_1790641 peak_n160_1790674;do
    (cd "$base/runs/$d";sha256sum --strict --status -c full.sha256)
done
for f in peak_affine320 peak_growth_affine peak_qpp_response peak_r2_response peak_r2_gas lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density ramses_snapshot_units;do
    show "tools/$f.py" > "$f.py"
done
sha256sum job.sbatch revision.txt plan.md policy.txt prior.json *.py {q,n}/{artifacts,inputs,full}.sha256 "$base"/runs/{peak_qpp_segment_1790641,peak_n160_1790674}/full.sha256 >inputs.sha256
if [[ -f qpp_route.sha256 ]]; then sha256sum --strict --status -c qpp_route.sha256; sha256sum qpp_route.sha256 >>inputs.sha256; fi
/home/kjhan/miniconda3/bin/python -sB peak_affine320.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt plan.md inputs.sha256 summary.json >artifacts.sha256
echo AFFINE320_VERIFIED >COMPLETE
