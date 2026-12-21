#!/bin/bash
#SBATCH --job-name=rar-flow-affine
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_growth_affine_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_growth_affine_%j.err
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
cmp "$0" <(show tools/peak_growth_affine.sbatch)
out=$base/analysis/peak_growth_affine_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_growth_affine_plan_2026-12-21.md >plan.md
echo 'Two existing Q/N pairs per site. No simulation or snapshots. 512 MiB allowance.' >policy.txt
cp "$0" job.sbatch
sha256sum revision.txt job.sbatch plan.md policy.txt >inputs.sha256
for key in qpp_growth_1799836 lpp_growth_1799847;do
    previous=$base/analysis/peak_$key
    site=${key:0:1}
    cmp "$previous/artifacts.sha256" <(show "results/peak_$key/artifacts.sha256")
    (cd "$previous"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    mkdir "$site"
    (
        cd "$site"
        cp "$previous/summary.json" old.json
        if [[ $site == l ]];then show results/peak_reference_zoom_1781057/summary.json > site.json
        else show results/peak_qpp_zoom_1790373/summary.json >site.json;cmp site.json "$previous/q/site.json";fi
        for d in q n q1 n1;do
            ln -s "$previous/$d" "$d"
            (cd "$d";test ! -e FAILED;sha256sum --strict --status -c full.sha256)
        done
        for f in peak_growth_affine peak_qpp_response peak_r2_response peak_r2_gas lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density ramses_snapshot_units;do
            show "tools/$f.py" > "$f.py"
        done
        /home/kjhan/miniconda3/bin/python -sB peak_growth_affine.py > ../"$site.json"
    )
    sha256sum "$previous/artifacts.sha256" "$site"/{old.json,site.json,*.py} "$site"/{q,n,q1,n1}/full.sha256 >>inputs.sha256
done
/home/kjhan/miniconda3/bin/python -IsB -c 'import json; print(json.dumps([json.load(open(s+".json")) for s in "ql"],indent=2))' >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt plan.md inputs.sha256 summary.json >artifacts.sha256
echo AFFINE_GROWTH_VERIFIED >COMPLETE
