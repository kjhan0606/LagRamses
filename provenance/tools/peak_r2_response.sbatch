#!/bin/bash
#SBATCH --job-name=rar-r2-response
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_response_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_response_%j.err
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
cmp "$0" <(show tools/peak_r2_response.sbatch)
out=$base/analysis/peak_r2_response_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_r2_response_plan_2026-12-21.md >plan.md
echo 'Fixed Eulerian L11 volumes, three existing snapshots. No new dumps or backups. 512 MiB diagnostics.' >policy.txt
show tools/peak_r2_response.py >task.py
show results/peak_r2_gas_1799703/summary.json >previous.json
for f in peak_r2_gas lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density ramses_snapshot_units;do
    show "tools/$f.py" > "$f.py"
done
ln -s "$base/initial_conditions/peak_r2_fields_1799585" fields
cmp fields/artifacts.sha256 <(show results/peak_r2_fields_1799585/artifacts.sha256)
(cd fields; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 fields.sha256)
ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_r2_early_q_F4oFS9K6 q
ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_r2_early_l_GqEnVP52 l
ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_r2_early_n_NQWUuNKu n
cmp q/ramses_final3d n/ramses_final3d
sed 's/^ use_mond=\.true\.$/ use_mond=.false./' q/effective.nml |cmp - n/effective.nml
for f in ic{8..11} ssp;do test "q/$f" -ef "n/$f";done
for b in q n l;do
    revision=e94c8b34b100c2b1f00454ee3321ec15260679d7
    case $b in
    q) id=1799678;;
    n) id=1799762;revision=5c97b2d7394c987e26773fde089489023b13d275;;
    l) id=1799679;;
    esac
    (cd "$b";test ! -e FAILED
     grep -Fxq "R2_EARLY_VERIFIED $b" COMPLETE
     grep -Fxq "$id" jobid.txt
     grep -Fxq "$revision" revision.txt
     cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_r2_early_$b.sbatch")
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
done
sha256sum job.sbatch revision.txt policy.txt plan.md *.py previous.json {q,n,l}/{artifacts,inputs,full}.sha256 fields/{artifacts,fields}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt plan.md inputs.sha256 summary.json >artifacts.sha256
echo R2_RESPONSE_MEASURED >COMPLETE
