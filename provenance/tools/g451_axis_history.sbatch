#!/bin/bash
#SBATCH --job-name=rar-g451-axis-z29
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --dependency=afterok:1924440
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_axis_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_axis_history_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=$1
[[ $# == 1 && $revision =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
show() { git -C "$repo" show "$revision:provenance/$1"; }
cmp "$0" <(show tools/g451_axis_history.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python=/home/kjhan/miniconda3/bin/python
out=$base/analysis/g451_axis_history_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$revision" >revision.txt
available=$(df -PB1 . | awk 'END {print $4}')
(( available > 1073741824 ))
printf '%s\n' 'G451 at redshifts 39 and 29. Read the two pairs of existing checkpoints.' \
    'Measure proper deformation. No simulation, new snapshots, backups or restart.' \
    "available_bytes=$available budget_bytes=1073741824" >policy.txt
previous=$base/analysis/g451_strain_1919561
original=049045ab40293f8ae1734fa57d6ff7d37b64d8f3
(cd "$previous"; test ! -e FAILED;grep -Fxq G451_STRAIN_VERIFIED COMPLETE; grep -Fxq "$original" revision.txt
 sha256sum --strict --status -c inputs.sha256 sources.sha256 artifacts.sha256)
for name in g451_compression g451_deformation g451_strain g451_wave_pair lcdm_g205_spatial_refinement_z49 \
        lcdm_g434_trace_density ramses_snapshot_units zoom_paired_ages; do
    git -C "$repo" show "$original:provenance/tools/$name.py" >"$name.py"
    cmp "$previous/$name.py" "$name.py"
done
for name in g451_axis_history test_g451_axis_history;do show "tools/$name.py" >"$name.py";done
show results/g451_rms_flow_1924477/deformation/rates.json >rates.json
cmp "$previous/rates.json" rates.json
cp "$previous"/{parent_cells.csv.gz,matched.json} .
"$python" -sB -m unittest -v test_g451_axis_history >tests.log 2>&1 || { cat tests.log >&2; false; }
for epoch in 39 29;do
    if [[ $epoch == 39 ]]; then
        number=00005; l=1913267; q=1910324; parent=1924435
    else
        number=00006; l=1923828; q=1913546; parent=1924440
    fi
    ref=$base/analysis/g451_local_gas_$parent
    (cd "$ref";test ! -e FAILED;grep -Fxq "G451_LOCAL_GAS_VERIFIED $epoch" COMPLETE
     grep -Fxq d4af2cb7ca682f932f66febfa50c61a3d4daefdb revision.txt
     sha256sum --strict --status -c inputs.sha256 parents.sha256 artifacts.sha256)
    cmp parent_cells.csv.gz "$ref/parent_cells.csv.gz"
    sha256sum "$ref"/{inputs.sha256,parents.sha256,artifacts.sha256,snapshots.txt} >>sources.sha256
    for branch in l q;do
        job=$l
        if [[ $branch == q ]];then job=$q;fi
        run=$base/runs/g451_z${epoch}_${branch}_$job
        file=$run/output_$number/data_$number.h5
        [[ $(realpath "$file") == "$file" && ! -e $run/FAILED ]]
        grep -Fxq "G451_Z${epoch}_VERIFIED $branch" "$run/COMPLETE"
        (cd "$run";sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        sha256sum "$run"/{checkpoint.sha256,artifacts.sha256,summary.json} >>sources.sha256
        echo "$branch $file" >>"z$epoch.txt"
        stat -Lc '%n %d %i %s %y %z' "$file" >>before.txt
    done
    cmp "$ref/snapshots.txt" "z$epoch.txt"
done
sha256sum job.sbatch revision.txt z39.txt z29.txt sources.sha256 before.txt policy.txt \
    *.py tests.log parent_cells.csv.gz matched.json rates.json >inputs.sha256
"$python" -sB g451_axis_history.py >diagnostics.txt
sha256sum --strict --status -c inputs.sha256 sources.sha256
for epoch in 39 29;do
    while read -r model path;do stat -Lc '%n %d %i %s %y %z' "$path" >>after.txt;done <"z$epoch.txt"
done
cmp before.txt after.txt
sha256sum job.sbatch revision.txt z39.txt z29.txt tests.log inputs.sha256 sources.sha256 \
    before.txt after.txt policy.txt rates.json diagnostics.txt transitions.json >artifacts.sha256
echo G451_AXIS_HISTORY_VERIFIED >COMPLETE
