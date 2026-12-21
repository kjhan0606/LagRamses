#!/bin/bash
#SBATCH --job-name=rar-1672-midpoints
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=72G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_intermediate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_intermediate_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
mode=${2:-intermediate}
mesh=${3:-768}
case "$mode:$mesh" in
    intermediate:768|beam:768|beam:512) ;;
    *) exit 2 ;;
esac
out=$base/ngc1672_${mode}_$SLURM_JOB_ID
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1672_intermediate.sbatch")
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
catalog=provenance/results/mhongoose_dr3_screen_inputs
phot=provenance/results/mhongoose_ngc1672_outer_1766068
git -C "$repo" archive "$rev" provenance/tools "$catalog" "$phot" | tar xf -
(cd "$phot"; sha256sum --strict --status -c artifacts.sha256)
(cd "$project/data/mhongoose/dr3_s4g"; sha256sum --strict --status -c "$out/$catalog/s4g.sha256")
(cd "$project/data/phangs_alma/ngc1672"; sha256sum --strict --status -c "$out/$catalog/ngc1672_co.sha256")
witness=$base/ngc1672_warp_halo_1777837
(cd "$witness"; grep -Fxq NGC1672_WARP_HALO_VERIFIED COMPLETE
 cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/ngc1672_warp_halo_1777837/artifacts.sha256")
 sha256sum --strict --status -c artifacts.sha256)
cp "$witness/summary.json" witness.json
sha256sum witness.json "$catalog"/{s4g.sha256,ngc1672_co.sha256,files.csv,targets.csv,photometry.csv} "$phot/light.json" >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
for case in flat warped; do
    amplitude=0
    if [[ $case == warped ]]; then amplitude=0.6175; fi
    mkdir "$case"
    (cd "$case"; ln -s ../provenance provenance
     RAR_WARP_AMPLITUDE_DEG=$amplitude "$py" -sB provenance/tools/ngc1672_warp_field.py "$project/data" "$catalog" "$phot/light.json" phangs_geometry "$mesh" "--${mode}-rings" >solve.log)
done
if [[ $mesh == 512 ]]; then
    prior=provenance/results/ngc1672_grid_check_1777329/phangs_geometry
    git -C "$repo" show "$rev:$prior/forces_512_192.csv" >flat_reference.csv
    git -C "$repo" show "$rev:$prior/artifacts.sha256" | grep '  forces_512_192.csv$' | sed 's/  forces_512_192.csv$/  flat_reference.csv/' | sha256sum --strict --status -c -
    sha256sum flat_reference.csv >>inputs.sha256
fi
"$py" -sB provenance/tools/ngc1672_intermediate.py >comparison.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 {flat,warped}/{ring_fields.csv,solve.log,forces.csv} comparison.json >artifacts.sha256
if [[ $mode == beam ]]; then
    fit=provenance/results/ngc1672_five_rings_1802107
    git -C "$repo" show "$rev:$fit/fit.json" >fit.json
    git -C "$repo" show "$rev:$fit/artifacts.sha256" | grep '  fit.json$' | sha256sum --strict --status -c -
    "$py" -sB provenance/tools/ngc1672_beam.py "$project/data" "$catalog" "$phot/light.json" --fit >beam.json
    sha256sum fit.json beam.json {flat,warped}/dense_fields.csv >>artifacts.sha256
    echo NGC1672_BEAM_VERIFIED >COMPLETE
else
    echo NGC1672_INTERMEDIATE_VERIFIED >COMPLETE
fi
