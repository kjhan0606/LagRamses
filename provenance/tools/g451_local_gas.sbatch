#!/bin/bash
#SBATCH --job-name=rar-g451-local-gas
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=14G
#SBATCH --time=00:15:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_local_gas_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_local_gas_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=$1 epoch=$2
[[ ( $# == 2 || ( $# == 3 && $epoch == 24 && $3 =~ ^[1-9][0-9]*$ ) ) && $revision =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
case "$epoch" in
    39) number=00005; L=1913267; Q=1910324 ;;
    29) number=00006; L=1923828; Q=1913546 ;;
    24) number=00007; L=1927798; Q=${3:-1927799} ;;
    *) exit 2 ;;
esac
show() { git -C "$repo" show "$revision:provenance/$1"; }
cmp "$0" <(show tools/g451_local_gas.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python=/home/kjhan/miniconda3/bin/python
out=$base/analysis/g451_local_gas_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$revision" >revision.txt
echo "$epoch" >epoch.txt
available=$(df -PB1 . | awk 'END {print $4}')
(( available > 1073741824 ))
printf '%s\n' "G451 z=$epoch. Read both sealed outputs. Compare density peaks on identical L12 coverage." \
    'Read-only analysis. No simulation, new snapshots, backups or restart.' \
    "available_bytes=$available budget_bytes=1073741824" >policy.txt
for name in g451_local_gas test_g451_local_gas g451_well_history g451_gas_wells test_g451_gas_wells \
        g451_rank_epoch g451_writer ramses_snapshot_units lcdm_g205_spatial_refinement_z49 zoom_paired_ages; do
    if [[ $# == 2 && $epoch == 24 && $name == g451_rank_epoch ]]; then
        git -C "$repo" show "2666abff7912249693b7edc988eb4acca9787401:provenance/tools/$name.py" >"$name.py"
    else
        show "tools/$name.py" >"$name.py"
    fi
done
show results/g451_region_history_1860287/parent_cells.csv.gz >parent_cells.csv.gz
show results/g451_region_history_1860287/artifacts.sha256 | grep '  parent_cells.csv.gz$' |
    sha256sum --strict --status -c -
"$python" -sB -m unittest -v test_g451_gas_wells test_g451_local_gas >tests.log 2>&1 || { cat tests.log >&2; false; }
for branch in l q;do
    id=$L
    if [[ $branch == q ]];then id=$Q;fi
    run=$base/runs/g451_z${epoch}_${branch}_$id
    [[ $(realpath "$run") == "$run" && ! -e $run/FAILED ]]
    grep -Fxq "G451_Z${epoch}_VERIFIED $branch" "$run/COMPLETE"
    if [[ $branch == q && $# == 3 ]]; then
        (cd "$run"
         grep -Fxq "$(sha256sum bridge.sha256)" inputs.sha256
         grep -Fxq "$(sha256sum inputs.sha256)" artifacts.sha256
         sha256sum --strict --status -c bridge.sha256)
        number=00008
    fi
    file=output_$number/data_$number.h5
    [[ $(realpath "$run/$file") == "$run/$file" ]]
    grep -Fq "  $file" "$run/checkpoint.sha256"
    (cd "$run"; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    sha256sum "$run"/{checkpoint.sha256,artifacts.sha256,summary.json,effective.nml} >>parents.sha256
    stat -Lc '%n %d %i %s %y %z' "$run/$file" >>before.txt
    echo "$branch $run/$file" >>snapshots.txt
done
if [[ $epoch == 39 ]]; then
    sha256sum --strict --status -c - <<INPUT
35fb1c6555917cee1d7b1584056a6970b20be020b00d3cf0bf37768abaa505b1  $base/runs/g451_z39_l_1913267/checkpoint.sha256
3de6f8bda8672bb0d118322c071882f9eb5a46305ed8a710c0a88a07e8f48f37  $base/runs/g451_z39_q_1910324/checkpoint.sha256
INPUT
fi
sha256sum job.sbatch revision.txt snapshots.txt epoch.txt parents.sha256 before.txt policy.txt \
    *.py tests.log parent_cells.csv.gz >inputs.sha256
"$python" -sB g451_local_gas.py "$epoch"
sha256sum --strict --status -c inputs.sha256 parents.sha256
while read -r model path; do stat -Lc '%n %d %i %s %y %z' "$path" >>after.txt; done <snapshots.txt
cmp before.txt after.txt
gzip -t peaks.json.gz
sha256sum job.sbatch revision.txt epoch.txt snapshots.txt tests.log inputs.sha256 parents.sha256 \
    before.txt after.txt policy.txt report.json peaks.json.gz >artifacts.sha256
echo "G451_LOCAL_GAS_VERIFIED $epoch" >COMPLETE
