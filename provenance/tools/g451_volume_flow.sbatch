#!/bin/bash
#SBATCH --job-name=rar-g451-rms-flow
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=14G
#SBATCH --time=00:15:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_rms_flow_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_rms_flow_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=$1 epoch=$2
[[ $# == 2 && $revision =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
case "$epoch" in
    39) parent=1924435; number=00005; l=1913267; q=1910324 ;;
    29) parent=1924440; number=00006; l=1923828; q=1913546 ;;
    *) exit 2 ;;
esac
source_rev=d4af2cb7ca682f932f66febfa50c61a3d4daefdb
show() { git -C "$repo" show "$revision:provenance/tools/$1"; }
cmp "$0" <(show g451_volume_flow.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME NUMBA_DISABLE_JIT
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python=/home/kjhan/miniconda3/bin/python
ref=$base/analysis/g451_local_gas_$parent
out=$base/analysis/g451_rms_flow_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$revision" >revision.txt
echo "$epoch" >epoch.txt
available=$(df -PB1 . | awk 'END {print $4}')
(( available > 1073741824 ))
printf '%s\n' "G451 z=$epoch. Compare two choices of origin for the proper expansion in the same spheres." \
    'Read-only analysis. No simulation, new snapshots, backups or restart.' \
    "available_bytes=$available budget_bytes=1073741824" >policy.txt
(cd "$ref"; test ! -e FAILED;grep -Fxq "G451_LOCAL_GAS_VERIFIED $epoch" COMPLETE
 grep -Fxq "$source_rev" revision.txt; sha256sum --strict --status -c inputs.sha256 parents.sha256 artifacts.sha256)
if [[ $epoch == 39 ]];then
    git -C "$repo" show "$revision:provenance/results/g451_volume_flow_1924463/flow.json" >aperture.json
    sha256sum aperture.json >>reference.sha256
    for name in report.json peaks.json.gz artifacts.sha256;do
        cmp "$ref/$name" <(git -C "$repo" show "$revision:provenance/results/g451_local_gas_1924435/measured/$name")
    done
fi
sha256sum "$ref"/{inputs.sha256,parents.sha256,artifacts.sha256,revision.txt,report.json,peaks.json.gz} >>reference.sha256
cp "$ref"/{parent_cells.csv.gz,report.json,peaks.json.gz,snapshots.txt,parents.sha256} .
for name in g451_local_gas test_g451_local_gas g451_well_history g451_gas_wells test_g451_gas_wells \
        ramses_snapshot_units lcdm_g205_spatial_refinement_z49 zoom_paired_ages; do
    git -C "$repo" show "$source_rev:provenance/tools/$name.py" >"$name.py"
    cmp "$ref/$name.py" "$name.py"
done
for name in g451_volume_flow test_g451_volume_flow;do show "$name.py" >"$name.py";done
"$python" -sB -c 'import numba, numpy, scipy, h5py, sys; print(sys.version, numba.__version__, numpy.__version__, scipy.__version__, h5py.__version__); assert not numba.config.DISABLE_JIT' >versions.txt
"$python" -sB -m unittest -v test_g451_gas_wells test_g451_local_gas test_g451_volume_flow >tests.log 2>&1 || { cat tests.log >&2; false; }
for branch in l q;do
    job=$l
    if [[ $branch == q ]];then job=$q;fi
    run=$base/runs/g451_z${epoch}_${branch}_$job
    file=$run/output_$number/data_$number.h5
    [[ $(realpath "$file") == "$file" && ! -e $run/FAILED ]]
    grep -Fxq "G451_Z${epoch}_VERIFIED $branch" "$run/COMPLETE"
    (cd "$run"; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    echo "$branch $file" >>expected.txt
    stat -Lc '%n %d %i %s %y %z' "$file" >>before.txt
done
cmp snapshots.txt expected.txt
cmp "$ref/after.txt" before.txt
sha256sum job.sbatch revision.txt snapshots.txt epoch.txt parents.sha256 before.txt policy.txt \
    *.py tests.log parent_cells.csv.gz versions.txt report.json peaks.json.gz reference.sha256 >inputs.sha256
"$python" -sB g451_volume_flow.py "$epoch"
sha256sum --strict --status -c inputs.sha256 parents.sha256 reference.sha256
while read -r model path;do stat -Lc '%n %d %i %s %y %z' "$path" >>after.txt;done <snapshots.txt
cmp before.txt after.txt
gzip -t matched.json.gz
sha256sum job.sbatch revision.txt epoch.txt snapshots.txt tests.log inputs.sha256 parents.sha256 \
    before.txt after.txt versions.txt policy.txt reference.sha256 flow.json matched.json.gz >artifacts.sha256
echo "G451_RMS_FLOW_VERIFIED $epoch" >COMPLETE
