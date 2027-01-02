#!/bin/bash
#SBATCH --job-name=rar-g451-qflow-29
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_qflow_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_qflow_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $# == 1 && $1 =~ ^[0-9a-f]{40}$ && $SLURM_JOB_ID =~ ^[1-9][0-9]*$ ]]
rev=$1
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_qflow.sbatch)
out=$base/analysis/g451_qflow_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
free=$(df --output=avail -B1 . |tail -1)
(( free > 67108864 ))
printf 'Two original QUMOND dumps, read only. No new snapshots or backups. Budget 64 MiB. Free bytes %s.\n' "$free" >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_qflow test_g451_qflow g451_expansion g451_box_expansion ramses_snapshot_units \
         lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done
show results/g451_region_history_1860287/parent_cells.csv.gz >parent_cells.csv.gz
show results/g451_pair_update_1923299/measurements.json >measurements.json
echo '641009a37d3e2bbc9db00d9771fcf4507cb56884076f22d0b41cf24b097cb345  measurements.json
b85bb3698333f9222ad71a7a65496ebd228cce87431ed7716fb303258aeef4f8  parent_cells.csv.gz' |sha256sum --strict --status -c -
previous=$base/runs/g451_z39_q_1910324
current=$base/runs/g451_z29_q_1913546
echo "b88952ec6c89263dd3ee22a1ccdd1c5172dc2f28dcd7a03b87e70f15bdd7c9c3  $previous/artifacts.sha256
17026dd003bf7cd4bd6b3c25ed59be25dc36c10de4e99ced83ca7cb63382e9e2  $current/artifacts.sha256" |sha256sum --strict --status -c -
grep -Fxq "$(sha256sum "$previous/checkpoint.sha256")" "$current/inputs.sha256"
for z in 39 29;do
    if [[ $z == 39 ]];then path=$previous; num=00005; else path=$current; num=00006; fi
    file=output_$num/data_$num.h5
    [[ ! -e $path/FAILED && -f $path/$file && ! -L $path/$file ]]
    grep -Fxq "G451_Z${z}_VERIFIED q" "$path/COMPLETE"
    (cd "$path"
     grep -Fq "  $file" checkpoint.sha256
     grep -Fq "  output_$num/info_$num.txt" checkpoint.sha256
     for name in checkpoint.sha256 summary.json inputs.sha256;do grep -Fxq "$(sha256sum "$name")" artifacts.sha256;done
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    sha256sum "$path"/{COMPLETE,summary.json,checkpoint.sha256,artifacts.sha256} >>parents.sha256
    grep -F "  $file" "$path/checkpoint.sha256" |sed "s|  output_|  $path/output_|" >>snapshots.sha256
    echo "$path/$file" >>snapshots.txt
done
sha256sum job.sbatch *.py *.txt measurements.json parent_cells.csv.gz parents.sha256 snapshots.sha256 >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_qflow >tests.txt 2>&1
"$py" -sB g451_qflow.py >progress.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256 snapshots.sha256
sha256sum job.sbatch revision.txt policy.txt snapshots.txt inputs.sha256 parents.sha256 snapshots.sha256 \
    tests.txt progress.txt flow.json >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo G451_QFLOW_VERIFIED >COMPLETE
