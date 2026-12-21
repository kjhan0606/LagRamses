#!/bin/bash
#SBATCH --job-name=rar-1672-beamfit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_beam_fit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_beam_fit_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
id=$2
options=()
if [[ ${3:-} == shape ]]; then options=(--shape-range); elif [[ $# != 2 ]]; then exit 2; fi
[[ $id =~ ^[0-9]+$ ]]
source_run=$base/ngc1672_beam_$id
(cd "$source_run"; grep -Fxq NGC1672_BEAM_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
out=$base/ngc1672_beam_fit_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/ngc1672_beam_fit.sbatch")
echo "$rev" >revision.txt
catalog=provenance/results/mhongoose_dr3_screen_inputs
phot=provenance/results/mhongoose_ngc1672_outer_1766068
git -C "$repo" archive "$rev" provenance/tools "$catalog" "$phot" | tar xf -
(cd "$phot"; sha256sum --strict --status -c artifacts.sha256)
(cd "$project/data/mhongoose/dr3_s4g"; sha256sum --strict --status -c "$out/$catalog/s4g.sha256")
cp "$source_run"/{fit,witness,comparison}.json .
for model in flat warped; do mkdir "$model"; cp "$source_run/$model/dense_fields.csv" "$model/"; done
hi=$project/data/mhongoose/dr3_r05/J0445-59
sha256sum "$hi"/r05_t00_{mom0_pb,mask-2d,primbeam}.fits "$source_run/artifacts.sha256" {fit,witness,comparison}.json {flat,warped}/dense_fields.csv >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB provenance/tools/ngc1672_warp_test.py >geometry_test.txt
"$py" -sB provenance/tools/ngc1672_beam.py "$project/data" "$catalog" "$phot/light.json" --fit "${options[@]}" >profile.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 geometry_test.txt profile.json >artifacts.sha256
echo NGC1672_BEAM_FIT_VERIFIED >COMPLETE
