#!/bin/bash
#SBATCH --job-name=rar-qpp-growth
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_growth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_growth_%j.err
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
cmp "$0" <(show tools/peak_qpp_growth.sbatch)
out=$base/analysis/peak_qpp_growth_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_qpp_growth_plan_2026-12-21.md >plan.md
echo 'L14 and volume-averaged L11 fields, six existing snapshots. No new dumps or backups. 512 MiB diagnostics.' >policy.txt
show tools/peak_qpp_growth.py >task.py
for f in peak_qpp_response peak_r2_response peak_r2_gas lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density ramses_snapshot_units;do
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
show results/peak_qpp_response_1799782/summary.json >previous.json
stage(){
    ln -s "$base/runs/$2" "$1"
    (cd "$1"
     test ! -e FAILED
     grep -Fxq "$3" COMPLETE
     echo "$4  artifacts.sha256" | sha256sum --strict --status -c -
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
}
stage q1 peak_qpp_segment_1790641 QPP_SEGMENT_VERIFIED ada0bab3b7dbf39a5bc7b500f022e9ad83c6549a60d1f927b4b90f42e9026293
stage n1 peak_n160_1790674 'NEWTON_STEP160_VERIFIED q_PP' 8ff023e1058142b89801df5f9adedcdcb27f6f63de008dbc921a926ac3936d2b
stage l1 peak_qpp_lsegment_1790654 QPP_LCDM_SEGMENT_VERIFIED e950fc39f3d61a5388f53fd21346848012f6100be52e70d504c9245b3097a7ab
cmp q/site.json q1/site.json
cmp q/site.json l1/site.json
grep -Fxq q_PP n1/site.txt
test q/output_00001 -ef q1/output_00001
cmp q/ramses_final3d q1/ramses_final3d
cmp q/ramses_final3d n1/ramses_final3d
test "$(grep -c '  ic[0-9]' q/inputs.sha256)" = 70
cmp <(grep '  ic[0-9]' q/inputs.sha256|sort) <(grep '  ic[0-9]' n1/inputs.sha256|sort)
for b in q n l;do
    for f in ic{8..14};do test "$b/$f/ic_deltab" -ef "${b}1/$f/ic_deltab";done
done
sha256sum job.sbatch revision.txt policy.txt plan.md previous.json *.py {q,n,l,q1,n1,l1}/{artifacts,inputs,full}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt plan.md inputs.sha256 summary.json >artifacts.sha256
echo QPP_GROWTH_MEASURED >COMPLETE
