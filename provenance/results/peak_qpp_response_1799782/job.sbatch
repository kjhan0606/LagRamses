#!/bin/bash
#SBATCH --job-name=rar-qpp-response
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_response_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_response_%j.err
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
cmp "$0" <(show tools/peak_qpp_response.sbatch)
out=$base/analysis/peak_qpp_response_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_qpp_response_plan_2026-12-21.md >plan.md
echo 'L14 and volume-averaged L11 fields, three existing snapshots. No new dumps or backups. 512 MiB diagnostics.' >policy.txt
show tools/peak_qpp_response.py >task.py
for f in peak_r2_response peak_r2_gas lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density ramses_snapshot_units;do
    show "tools/$f.py" > "$f.py"
done
for key in q_1790529 n_1790597 l_1790530;do
    b=${key:0:1}
    ln -s "$base/runs/peak_qpp_early_$key" "$b"
    cmp "$b/artifacts.sha256" <(show results/peak_qpp_early_$key/artifacts.sha256)
    (cd "$b";test ! -e FAILED
     grep -Fxq "QPP_EARLY_VERIFIED $b" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
done
cmp q/site.json l/site.json
cmp q/site.json n/site.json
cmp q/ramses_final3d n/ramses_final3d
sed 's/^ use_mond=\.true\.$/ use_mond=.false./' q/effective.nml |cmp - n/effective.nml
for f in ic{8..14} ssp;do test "q/$f" -ef "n/$f";done
sha256sum job.sbatch revision.txt policy.txt plan.md *.py {q,n,l}/{artifacts,inputs,full}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt plan.md inputs.sha256 summary.json >artifacts.sha256
echo QPP_RESPONSE_MEASURED >COMPLETE
