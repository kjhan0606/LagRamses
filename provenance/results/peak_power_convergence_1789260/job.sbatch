#!/bin/bash
#SBATCH --job-name=rar-power-conv
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_power_convergence_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_power_convergence_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_power_convergence.sbatch")
out=$base/analysis/peak_power_convergence_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
mode=${2:?}
for name in peak_power_convergence peak_internal_power ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
stage(){
    ln -s "$base/runs/$2" "$1"
    echo "$1 $2" >>sources.txt
    grep -Fxq "$3" "$1/COMPLETE"
    (cd "$1";sha256sum --strict --status -c artifacts.sha256 full.sha256)
    sha256sum "$1"/{artifacts.sha256,full.sha256,inputs.sha256} >>inputs.sha256
    cmp q13/ramses_final3d "$1/ramses_final3d"
}
stage q13 peak_cut13_series_1778153 "CUT13_SERIES_VERIFIED q"
stage n13 peak_cut13_series_1778154 "CUT13_SERIES_VERIFIED n"
case "$mode" in
growth|late)
stage qlong peak_cut13_series_1778781 "CUT13_EXTENDED_VERIFIED q"
stage nlong peak_cut13_series_1778798 "CUT13_EXTENDED_VERIFIED n"
if [[ $mode == late ]];then
    stage qfine peak_dual_segment_1777535 DUAL_L14_SEGMENT_VERIFIED
    stage nfine peak_dual_newton_1778799 DUAL_NEWTON_EXTENDED_VERIFIED
    # This run restarted from step 8. Bind the parent manifest and checkpoint
    # to the restart before using the parent's IC hashes for the comparison.
    parent=$base/runs/peak_dual_series_1776625
    test qfine/output_00001 -ef "$parent/output_00001"
    grep -Fxq DUAL_SERIES_VERIFIED "$parent/COMPLETE"
    (cd qfine; sha256sum --strict --status -c inputs.sha256)
    for f in artifacts.sha256 full.sha256;do
        grep -Fxq "$(sha256sum "$parent/$f")" qfine/inputs.sha256
    done
    (cd "$parent";sha256sum --strict --status -c artifacts.sha256 full.sha256)
    sha256sum "$parent"/{artifacts.sha256,full.sha256,inputs.sha256} >> inputs.sha256
    echo "qfine_parent $parent" >>sources.txt
fi
grep -E '  ic[0-9]' q13/inputs.sha256 >common_ic.txt
for m in n13 qlong nlong qfine nfine;do
    if [[ -d $m ]];then
        input=$m/inputs.sha256
        if [[ $m == qfine ]];then input=$parent/inputs.sha256;fi
        grep -E '  ic[0-9]' "$input" | grep -v '  ic14/' | cmp common_ic.txt -
    fi
done
git -C "$repo" show "$rev:provenance/results/peak_power_convergence_1782829/summary.json" >reference.json
;;
space)
stage q14 peak_dual_series_1776625 DUAL_SERIES_VERIFIED
stage n14 peak_dual_newton_1777551 DUAL_NEWTON_VERIFIED
for m in n13 q14 n14;do
    cmp <(grep -E '  ic[0-9]' q13/inputs.sha256) <(grep -E '  ic[0-9]' "$m/inputs.sha256"|grep -v '  ic14/')
done
git -C "$repo" show "$rev:provenance/results/peak_power_gradient_1782807/summary.json" >reference.json
;;
time)
stage qhalf peak_cut13_series_1782634 "CUT13_HALF_VERIFIED q"
stage nhalf peak_cut13_series_1782635 "CUT13_HALF_VERIFIED n"
for m in n13 qhalf nhalf;do
    cmp <(grep -E '  ic[0-9]' q13/inputs.sha256) <(grep -E '  ic[0-9]' "$m/inputs.sha256")
done
for m in q n; do
    sed -e 's/^ nstepmax=9$/ nstepmax=17/' -e 's/^ foutput=8$/ foutput=16/' "${m}13/effective.nml" | cmp - "${m}half/effective.nml"
done
(cd q13;grep '  ic13/ic_deltab$' inputs.sha256 |sha256sum --strict --status -c -)
echo '{}' >reference.json
;;
*) exit 2 ;;
esac
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -sB peak_power_convergence.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum *.py inputs.sha256 sources.txt job.sbatch revision.txt reference.json summary.json >artifacts.sha256
echo POWER_CONVERGENCE_VERIFIED >COMPLETE
