#!/bin/bash
#SBATCH --job-name=rar-g451-envnext
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=9G
#SBATCH --time=00:12:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_envnext_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_envnext_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
stage=$2
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_envnext.sbatch)
parent=$base/analysis/g451_env_1894990
grep -Fxq G451_ENV_VERIFIED "$parent/COMPLETE"
test ! -e "$parent/FAILED"
(cd "$parent"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 sources.sha256)
case $stage in
    extend) l=$base/runs/g451_extend_l_1804770; num=00003; marker=EXTENDED ;;
    step621)
        l=$base/runs/g451_step621_l_1804836; num=00004; marker=STEP621
        test "$SLURM_JOB_ID" != "${3:?replay id}"
        replay=$base/analysis/g451_envnext_$3
        grep -Fxq G451_ENVNEXT_VERIFIED_extend "$replay/COMPLETE"
        cmp "$0" "$replay/job.sbatch"
        grep -Fxq "$rev" "$replay/revision.txt"
        cmp "$parent/artifacts.sha256" "$replay/parent.sha256"
        (cd "$replay"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        ;;
    *) exit 2 ;;
esac
p="$l/output_$num/data_$num.h5"
[[ -f $p && ! -L $p ]]
(cd "$l"
 test ! -e FAILED
 grep -Fxq "G451_${marker}_VERIFIED l" COMPLETE
 grep -Fq "  output_$num/data_$num.h5" checkpoint.sha256
 grep -Fq "  output_$num/info_$num.txt" checkpoint.sha256
 sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
out=$base/analysis/g451_envnext_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$p" >latest.txt
echo "Use archived Q gas field at $stage with one matched LCDM output. No evolution or dumps." >policy.txt
for f in g451_envnext g451_env g451_six g451_expansion g451_mode_forces g451_paired_force g451_box_expansion \
    g451_gas_peaks g451_birth_conditions peak_uniform_force ramses_snapshot_units \
    lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done
cp "$parent/artifacts.sha256" parent.sha256
cp "$parent/fields.csv" old.csv
cp "$parent/checks.json" archive.json
cp "$parent/expansion.json" .
sha256sum "$l"/{summary.json,artifacts.sha256,checkpoint.sha256} >sources.sha256
sha256sum *.py *.json old.csv *.txt job.sbatch sources.sha256 parent.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_envnext.py "$stage"
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 parent.sha256 sources.sha256 latest.txt \
    fields.csv paired.csv checks.csv >artifacts.sha256
echo "G451_ENVNEXT_VERIFIED_$stage" >COMPLETE
