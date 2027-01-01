#!/bin/bash
#SBATCH --job-name=rar-g451-flow-fraction
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:03:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_flow_fraction_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_flow_fraction_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
parent_rev=ac061502b4e6c6f7ed3f70dc005cbb9383839b03
parent=$base/analysis/g451_proper_rotation_history_1917901
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_flow_fraction.sbatch)
out=$base/analysis/g451_flow_fraction_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test ! -e "$parent/FAILED"
grep -Fxq G451_PROPER_ROTATION_HISTORY_VERIFIED "$parent/COMPLETE"
grep -Fxq "$parent_rev" "$parent/revision.txt"
cmp "$parent/job.sbatch" <(git -C "$repo" show "$parent_rev:provenance/tools/g451_proper_rotation_history.sbatch")
(cd "$parent"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_flow_fraction test_g451_flow_fraction ramses_snapshot_units; do
    show "tools/$f.py" >"$f.py"
done
show results/g451_first_common_expansion_20270101/archived_l12_headers.json >headers.json
sha256sum *.py job.sbatch revision.txt headers.json "$parent"/{COMPLETE,artifacts.sha256,inputs.sha256,rings.csv,centre_rings.json,paired_z49.json,qumond_z39.json} >inputs.sha256
module purge
unset LD_LIBRARY_PATH PYTHONHOME PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB test_g451_flow_fraction.py -v >tests.log 2>&1
"$py" -sB g451_flow_fraction.py "$parent" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 tests.log summary.json bounds.csv >artifacts.sha256
echo G451_FLOW_FRACTION_VERIFIED >COMPLETE
cat summary.json
