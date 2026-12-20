#!/bin/bash
#SBATCH --job-name=rar-ic1954-beam
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_beam_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_beam_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ic1954_beam.sbatch)
parent=$base/ic1954_planes_1793898
(cd "$parent"
 grep -Fxq IC1954_MIDPLANES_VERIFIED COMPLETE
 grep -Fxq cfe87cdbff083424af886093aba1f14ede635e56 revision.txt
 sha256sum --strict --status -c artifacts.sha256 planes.sha256 inputs.sha256)
out=$base/ic1954_beam_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail . | tail -1)" -gt 1073741824
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Intensity and static midplanes only. No measured velocity, new dump or backup." >policy.txt
for code in ic1954_beam disc_linear_response peak_ddo154_{los,rings,split};do
    show "tools/$code.py" > "$code.py"
done
show results/ddo154_force_grid_1753354/ring_fields.json > rings.json
show results/mhongoose_dr3_photometry_1765694/light.json > light.json
sha256sum job.sbatch revision.txt policy.txt *.py rings.json light.json "$parent"/{artifacts,planes}.sha256 >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -c 'from peak_ddo154_los import controls; print(controls())' > controls.txt
"$py" -sB ic1954_beam.py "$parent/predictions" >report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 controls.txt report.txt velocity.json >artifacts.sha256
echo IC1954_BEAM_RESPONSE_MEASURED > COMPLETE
