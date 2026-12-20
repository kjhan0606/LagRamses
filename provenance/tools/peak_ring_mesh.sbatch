#!/bin/bash
#SBATCH --job-name=rar-ring-mesh
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_mesh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_mesh_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
step=$2
[[ $rev =~ ^[0-9a-f]{40}$ && $step =~ ^(8|160)$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_ring_mesh.sbatch)
out=$base/analysis/peak_ring_mesh_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Pilot ring averages at step $step. No simulation, snapshot or backup. 1 GiB allowance." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_ring_mesh peak_aperture peak_cut13_compare peak_common_increment peak_zoom_curl peak_eint_gate lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show tools/$name.py >"$name.py"
done
stage(){
    local folder=$1 run=$2 marker=$3
    ln -s "$base/runs/$run" "$folder"
    grep -Fxq "$marker" "$folder/COMPLETE"
    (cd "$folder";sha256sum --strict --status -c artifacts.sha256
     if [[ $folder != l* ]];then sha256sum --strict --status -c full.sha256;fi)
    sha256sum "$folder"/{artifacts.sha256,inputs.sha256,COMPLETE} >>inputs.sha256
    echo "$folder $run" >>sources.txt
}
reference(){
    local d=$base/analysis/peak_fixed_pc_$2
    (cd "$d";grep -Fxq FIXED_PC_VERIFIED COMPLETE
     echo "$3  artifacts.sha256" |sha256sum --strict --status -c -
     sha256sum --strict --status -c artifacts.sha256)
    cp "$d/summary.json" "$1.json"
}
if [[ $step = 8 ]];then
    stage q13 peak_cut13_series_1778153 "CUT13_SERIES_VERIFIED q"
    stage n13 peak_cut13_series_1778154 "CUT13_SERIES_VERIFIED n"
    stage q14 peak_dual_series_1776625 DUAL_SERIES_VERIFIED
    stage n14 peak_dual_newton_1777551 DUAL_NEWTON_VERIFIED
    stage l13 peak_cut13_lcdm_1778200 CUT13_LCDM_EARLY_VERIFIED
    stage l14 peak_zoom_lepoch_1776871 LCDM_ZOOM_EARLY_VERIFIED
    for b in q n l;do show results/peak_fixed_pc_1778776/summary.json >"$b.json";done
else
    stage q13 peak_cut13_series_1778781 "CUT13_EXTENDED_VERIFIED q"
    stage n13 peak_cut13_series_1778798 "CUT13_EXTENDED_VERIFIED n"
    stage q14 peak_dual_segment_1777535 DUAL_L14_SEGMENT_VERIFIED
    stage n14 peak_dual_newton_1778799 DUAL_NEWTON_EXTENDED_VERIFIED
    stage l13 peak_cut13_lcdm_1779078 CUT13_LCDM_SEGMENT_VERIFIED
    stage l14 peak_zoom_lepoch_1779077 LCDM_ZOOM_SEGMENT_VERIFIED
    reference q 1778797 ec780e3c5f3c836332058e0982cc2aa1e586abe4c5240099e85f0d21a0cdf558
    reference n 1778801 6b1a07e803726cb1446dcd0f15d9f55621e399ebfa2ea69ed3ad40fb5a15b7fd
    reference l 1779099 983dd6f8951ecf5b5ef6969fb75a21d699d842396b1d4e08ff6bcc2966093c48
fi
for folder in n13 q14 n14;do cmp q13/ramses_final3d "$folder/ramses_final3d";done
for m in q l;do cmp "${m}13/ic13/ic_deltab" "${m}14/ic13/ic_deltab";done
sha256sum job.sbatch revision.txt policy.txt *.py *.json sources.txt >>inputs.sha256
/home/kjhan/miniconda3/bin/python -sB peak_ring_mesh.py "$step" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 sources.txt summary.json rings.npz >artifacts.sha256
echo "RING_MESH_VERIFIED $step" >COMPLETE
