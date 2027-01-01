#!/bin/bash
#SBATCH --job-name=rar-g451-gas-wells
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=14G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_well_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_well_history_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=$1
[[ $# == 1 && $revision =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
show(){ git -C "$repo" show "$revision:provenance/$1"; }
cmp "$0" <(show tools/g451_well_history.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python=/home/kjhan/miniconda3/bin/python
out=$base/analysis/g451_well_history_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$revision" >revision.txt
printf '%s\n' 'Read five sealed snapshots for the G451 gas peaks. Compact tables only, zero snapshots and backups.' \
    'The saved LCDM gravity may lag the gas. Report sampled candidates only.' >policy.txt
for name in g451_gas_wells g451_well_history test_g451_gas_wells lcdm_g205_spatial_refinement_z49 \
            ramses_snapshot_units zoom_paired_ages; do
    show "tools/$name.py" >"$name.py"
done
show tools/g451_well_history.inputs >sources.txt
show g451_gas_wells.md >selection.md
show results/g451_region_history_1860287/parent_cells.csv.gz >parent_cells.csv.gz
show results/g451_region_history_1860287/artifacts.sha256 | grep '  parent_cells.csv.gz$' |
    sha256sum --strict --status -c -
"$python" -sB -m unittest -v test_g451_gas_wells >tests.log 2>&1 || { cat tests.log >&2; exit 1; }
test "$(wc -l <sources.txt)" = 5
while read -r stage branch name number checkpoint summary deck; do
    [[ $name == "g451_"$stage"_"$branch"_"* && $number =~ ^[0-9]{5}$ ]]
    run=$base/runs/$name
    [[ $(realpath "$run") == "$run" && ! -e $run/FAILED ]]
    case $stage in
        extend) marker=G451_EXTENDED_VERIFIED ;;
        step621) marker=G451_STEP621_VERIFIED ;;
        z39) marker=G451_Z39_VERIFIED ;;
        *) exit 2 ;;
    esac
    grep -Fxq "$marker $branch" "$run/COMPLETE"
    printf '%s  %s\n' "$checkpoint" "$run/checkpoint.sha256" "$summary" "$run/summary.json" \
        "$deck" "$run/effective.nml" >>parents.sha256
    snapshot=output_$number/data_$number.h5
    [[ $(realpath "$run/$snapshot") == "$run/$snapshot" ]]
    grep -Fq "  $snapshot" "$run/checkpoint.sha256"
    printf '%s %s %s\n' "$stage" "$branch" "$run/$snapshot" >>snapshots.txt
done <sources.txt
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt sources.txt snapshots.txt parents.sha256 policy.txt selection.md \
    *.py tests.log parent_cells.csv.gz >inputs.sha256
while read -r stage branch file; do
    (cd "$(dirname "$(dirname "$file")")"; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
done <snapshots.txt
"$python" -sB g451_well_history.py
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt sources.txt snapshots.txt tests.log inputs.sha256 parents.sha256 \
    selection.md policy.txt measurements.json >artifacts.sha256
echo G451_WELL_CANDIDATES_MEASURED >COMPLETE
