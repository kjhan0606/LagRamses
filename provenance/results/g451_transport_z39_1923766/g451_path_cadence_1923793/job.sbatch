#!/bin/bash
#SBATCH --job-name=rar-g451-path-cadence
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_path_cadence_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_path_cadence_%j.err
set -Eeuo pipefail
umask 077
module purge
module load gnu14
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
py=/home/kjhan/miniconda3/bin/python
[[ $# == 2 && $1 =~ ^[0-9a-f]{40}$ && $2 =~ ^(step621|z39)$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
rev=$1
final=$2
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_path_cadence.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_path_cadence_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$final, six existing G451 fields. No evolution, new snapshots or backups." >policy.txt
for name in g451_path_cadence test_g451_path_cadence g451_proper_density test_g451_pathlines g451_pathlines g451_strain g451_compression g451_wave_pair \
        lcdm_g434_trace_density zoom_paired_ages g451_amr_mass g451_refine \
        g451_birth_conditions g451_rank_epoch g451_writer ramses_snapshot_units \
        lcdm_g205_spatial_refinement_z49; do
    show "tools/$name.py" >"$name.py"
done
old=results/g451_region_history_1860287
prev=results/g451_pair_update_1890162
show "$old/parent_cells.csv.gz" >parent_cells.csv.gz
show "$prev/sample.csv.gz" >step621.csv.gz
show "$old/artifacts.sha256" | grep '  parent_cells.csv.gz$' >references.sha256
show "$prev/artifacts.sha256" | grep '  sample.csv.gz$' | sed 's/  sample/  step621/' >>references.sha256
show "$prev/sources.sha256" >step621.inputs
show "$old/inputs.sha256" >extend.inputs
if [[ $final == step621 ]]; then
    cp extend.inputs resume.inputs
else
    pair=$base/analysis/g451_pair_update_1923299
    (
        cd "$pair"
        test ! -e FAILED
        grep -Fxq 'G451_PAIR_VERIFIED z39' COMPLETE
        grep -Fxq e7331a8325078fe6eef3141507d146ec789888ad revision.txt
        for f in sample.csv.gz sources.sha256 snapshots.txt revision.txt; do
            grep -Fxq "$(sha256sum "$f")" artifacts.sha256
        done
        sha256sum --strict --status -c artifacts.sha256
    )
    cp "$pair/sources.sha256" z39.inputs
    cp "$pair/sample.csv.gz" z39.csv.gz
    grep '  sample.csv.gz$' "$pair/artifacts.sha256" | sed 's/  sample/  z39/' >>references.sha256
    sha256sum "$pair/"{COMPLETE,revision.txt,artifacts.sha256,sources.sha256} >pair.sha256
fi
sha256sum --strict --status -c references.sha256
check_input(){
    local stage=$1 model=$2 writer=$3 marker=$4 num=$5 run
    run=$base/runs/g451_${stage}_${model}_$writer
    grep -Fxq "$(sha256sum "$run/checkpoint.sha256")" "$stage.inputs" || return 1
    (
        cd "$run" && test ! -e FAILED &&
        grep -Fxq "G451_${marker}_VERIFIED $model" COMPLETE &&
        grep -q "  output_$num/data_$num.h5$" checkpoint.sha256 &&
        sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
    ) || return 1
    sha256sum "$run/"{COMPLETE,artifacts.sha256,checkpoint.sha256,effective.nml,summary.json} >>"$model.sha256"
}
lineage(){
    check_input extend "$1" "$3" EXTENDED 00003 || return 1
    check_input step621 "$1" "$2" STEP621 00004 || return 1
    if [[ $final == step621 ]]; then
        check_input resume "$1" "$5" RESUMED 00002
    else
        check_input z39 "$1" "$4" Z39 00005
    fi
}
lineage l 1804836 1804770 1913267 1802556 &
left=$!
lineage q 1804835 1804769 1910324 1802555 &
right=$!
rc=0
wait "$left" || rc=$?
wait "$right" || rc=$?
(( rc == 0 ))
cat l.sha256 q.sha256 >parents.sha256
if [[ $final == z39 ]]; then cat pair.sha256 >>parents.sha256; fi
sha256sum job.sbatch revision.txt policy.txt references.sha256 parents.sha256 *.py *.inputs *.csv.gz >inputs.sha256
"$py" -sB -m unittest -v test_g451_pathlines test_g451_path_cadence >tests.log 2>&1
"$py" -sB g451_path_cadence.py "$base/runs" "$final"
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt policy.txt references.sha256 inputs.sha256 parents.sha256 tests.log cadence.json >artifacts.sha256
echo "G451_PATH_CADENCE_VERIFIED $final" >COMPLETE
