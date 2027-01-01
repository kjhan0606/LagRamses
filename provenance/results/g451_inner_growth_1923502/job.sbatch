#!/bin/bash
#SBATCH --job-name=rar-g451-inner-ic
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_inner_growth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_inner_growth_%j.err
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
cmp "$0" <(show tools/g451_inner_growth.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_inner_growth_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "G451 gas mass from archived tables only. No snapshots or backups." >policy.txt
for name in g451_inner_growth test_g451_inner_growth; do
    show "tools/$name.py" >"$name.py"
done
table(){
    show "results/$1/$2" >"$2"
    show "results/$1/artifacts.sha256" | awk -v f="$2" '$2==f{print; n++} END{exit n!=1}' >>references.sha256
}
table g451_region_history_1860287 parent_cells.csv.gz
table g451_translated_mass_1923404 cells.csv.gz
table zoom_inner_origins_1804608 membership.csv
sha256sum --strict --status -c references.sha256
sha256sum job.sbatch revision.txt policy.txt references.sha256 *.py >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB test_g451_inner_growth.py -v >tests.txt 2>&1
"$py" -sB g451_inner_growth.py
sha256sum --strict --status -c inputs.sha256 references.sha256
sha256sum job.sbatch revision.txt policy.txt references.sha256 inputs.sha256 tests.txt comparison.json >artifacts.sha256
echo "G451_INNER_GROWTH_VERIFIED step621" >COMPLETE
