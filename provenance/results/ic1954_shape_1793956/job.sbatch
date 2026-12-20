#!/bin/bash
#SBATCH --job-name=rar-ic1954-shape
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_shape_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_shape_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
module purge
module load python/3.11
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ic1954_shape.sbatch")
out=$base/ic1954_shape_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
test "$(df -B1 --output=avail . |tail -1)" -gt 1073741824
echo "Read S4G and MHONGOOSE H I images only. Zero snapshots or backups." >policy.txt
data=$project/data/mhongoose
inputs=provenance/results/mhongoose_dr3_screen_inputs
parent=provenance/results/mhongoose_dr3_photometry_1765694
git -C "$repo" archive "$rev" provenance/tools "$inputs" "$parent" | tar -xf -
(cd "$parent";grep -Fxq MHONGOOSE_DR3_PHOTOMETRY_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
grep '  IC1954' "$inputs/s4g.sha256" >photometry.sha256
(cd "$data/dr3_s4g";sha256sum --strict --status -c "$out/photometry.sha256")
sha256sum job.sbatch revision.txt policy.txt photometry.sha256 "$inputs"/{targets,files,ic1954_r00,photometry}.csv "$parent/light.json" provenance/tools/ic1954_shape.py >inputs.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB provenance/tools/ic1954_shape.py "$data" "$inputs" "$parent/light.json" >report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt photometry.sha256 inputs.sha256 report.txt shape.json >artifacts.sha256
echo IC1954_SKY_MOMENTS_MEASURED >COMPLETE
