#!/bin/bash
#SBATCH --job-name=rar-dwarf-pairs
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_pair_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_pair_check_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
mode=${2:?replay or cross}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_pair_check.sbatch")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/analysis/dwarf_pair_check_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir products
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf 'Read archived z=0 data only. No dumps, backups or IC files generated. mode=%s free_bytes=%s\n' "$mode" "$free" > output_policy.txt
check_input(){
    grep -Fxq "$2" "$1/COMPLETE"
    grep -Fxq "$3" "$1/revision.txt"
    (cd "$1";sha256sum -c --status artifacts.sha256)
    sha256sum "$1"/{COMPLETE,revision.txt,artifacts.sha256} >> parents.sha256
}
check_side(){
    local n=$1 catdir=$base/analysis/dwarf_catalog_$2 trace=$base/analysis/dwarf_trace_all_$3 snap=$4
    local cr=99c5873c41d7d4aeebc1e9dc6d5d7efc555c57e5 tr=5390a437e1635ba661133b690e514dadf2c72011
    if [[ "$n" == 512 ]]; then cr=$rev; tr=$rev; fi
    check_input "$catdir" "DWARF_CATALOG_${n}_VERIFIED" "$cr"
    check_input "$trace" "DWARF_TRACE_${n}_VERIFIED" "$tr"
    (cd "$catdir";sha256sum -c --status products/grouping.sha256)
    awk -v path="$snap" '$2==path {print}' "$catdir/parents.sha256" >> parents.sha256
    test "$(grep -Fc "  $snap" parents.sha256)" -eq 1
    sha256sum "$catdir"/{catalog.csv,groups.tag,converted/id_by_row.npy,products/{shortlist.csv,summary.json,candidate_m200c.csv}} "$trace"/products/{groups.csv,centers.json} >> parents.sha256
    grep -Fxq "$(sha256sum "$catdir/artifacts.sha256")" "$trace/parents.sha256"
}
for input in dwarf_catalog_1756883 dwarf_trace_all_1756982;do
    cmp "$base/analysis/$input/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/$input/artifacts.sha256")
done
check_side 256 1756883 1756982 "$base/runs/lcdm_z0_parent_direct_1271100/output_00003/data_00003.h5"
extra=()
if [[ "$mode" == cross ]]; then
    [[ ${3:?catalogue} =~ ^[0-9]+$ && ${4:?trace} =~ ^[0-9]+$ && ${5:?links} =~ ^[0-9]+$ ]]
    catdir=$base/analysis/dwarf_catalog_$3
    snap=$(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B -c 'import json,sys; m=json.load(open(sys.argv[1])); assert abs(m["aexp"]-1)<1e-8 and m["particle_count"]==512**3; print(m["snapshot"])' "$catdir/products/summary.json")
    check_side 512 "$3" "$4" "$snap"
    links=$base/analysis/dwarf_overlap_$5
    check_input "$links" DWARF_OVERLAP_cross_VERIFIED "$rev"
    extra=("$catdir" "$base/analysis/dwarf_trace_all_$4" "$snap" "$links")
    sha256sum "$links"/products/{coarse,fine}.csv >> parents.sha256
    for input in dwarf_catalog_1756883 dwarf_catalog_$3; do
        grep -Fxq "$(sha256sum "$base/analysis/$input/artifacts.sha256")" "$links/parents.sha256"
    done
else
    test "$mode" == replay
fi
sha256sum -c --status parents.sha256
git -C "$repo" archive "$rev" provenance/tools/{dwarf_pair_check,dwarf_trace_all,dwarf_overlap,rar_dwarf_rank,rar_dwarf_ids,lcdm_z0_candidate_lagrangian_trace,lcdm_z0_center_sensitivity}.py | tar -xf -
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/dwarf_pair_check.py "$mode" "$base" products "${extra[@]}" > products/checks.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DWARF_PAIR_${mode}_VERIFIED > COMPLETE
