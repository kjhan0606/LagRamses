#!/bin/bash
#SBATCH --job-name=rar-g451-inner39
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_inner_follow_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_inner_follow_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $# == 1 && $1 =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_inner_follow.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_inner_follow_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Follow fixed pairs from G451 tables at z=49 and 39. No snapshots or backups." >policy.txt
for name in g451_inner_follow test_g451_inner_follow; do
    show "tools/$name.py" >"$name.py"
done
prior=g451_inner_growth_1923502
show "results/$prior/comparison.json" >comparison.json
show results/g451_translated_mass_1923404/cells.csv.gz >cells49.csv.gz
show results/zoom_inner_origins_1804608/membership.csv >membership.csv
show "results/$prior/bundle.sha256" | awk '
    $2=="comparison.json" {print; n++}
    $2=="../g451_translated_mass_1923404/cells.csv.gz" {print $1"  cells49.csv.gz"; n++}
    $2=="../zoom_inner_origins_1804608/membership.csv" {print $1"  membership.csv"; n++}
    END {exit n!=3}' >references.sha256
parent=$base/analysis/g451_translated_mass_1923425
source_rev=d46e4348a25e2a87518ed7e7507a6da70b470ad6
(
    cd "$parent"
    test ! -e FAILED
    grep -Fxq "G451_TRANSLATED_MASS_VERIFIED z39" COMPLETE
    grep -Fxq "$source_rev" revision.txt
    cmp job.sbatch <(git -C "$repo" show "$source_rev:provenance/tools/g451_translated_mass.sbatch")
    sha256sum --strict --status -c artifacts.sha256
    awk '$2=="cells.csv.gz" {print $1"  cells39.csv.gz"; n++}
         $2=="result.json" {print $1"  result39.json"; n++}
         END {exit n!=2}' artifacts.sha256
) >>references.sha256
cp "$parent/cells.csv.gz" cells39.csv.gz
cp "$parent/result.json" result39.json
sha256sum --strict --status -c references.sha256
sha256sum job.sbatch revision.txt policy.txt references.sha256 *.py >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB test_g451_inner_follow.py -v >tests.txt 2>&1
"$py" -sB g451_inner_follow.py
sha256sum --strict --status -c inputs.sha256 references.sha256
sha256sum job.sbatch revision.txt policy.txt references.sha256 inputs.sha256 tests.txt follow.json >artifacts.sha256
echo "G451_INNER_FOLLOW_VERIFIED z39" >COMPLETE
