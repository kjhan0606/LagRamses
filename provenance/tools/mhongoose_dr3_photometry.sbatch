#!/bin/bash
#SBATCH --job-name=rar-mhongoose-light
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_dr3_photometry_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_dr3_photometry_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
rev=$1
mode=${2:-r05}
geometry=()
co_files=()
case "$mode" in
    r05) manifest=files.csv ;;
    ngc1672-phangs|ngc1672-outer)
        manifest=files.csv
        if [[ "$mode" == ngc1672-outer ]]; then
            co_dir=$project/data/phangs_alma/ngc1672
            co_files=("$co_dir"/ngc1672_12m+7m+tp_co21_broad_{mom0,emom0}.fits)
        fi
        mode=r05
        geometry=(--external-geometry provenance/results/mhongoose_dr3_screen_inputs/ngc1672_phangs_geometry.csv)
        ;;
    r00) manifest=ic1954_r00.csv ;;
    *) exit 2 ;;
esac
script=provenance/tools/mhongoose_dr3_photometry.sbatch
inputs=provenance/results/mhongoose_dr3_screen_inputs
screen=$base/analysis/mhongoose_dr3_screen_1765669
s4g=$project/data/mhongoose/dr3_s4g
cmp "$0" <(git -C "$repo" show "$rev:$script")
(cd "$screen"; grep -Fxq MHONGOOSE_DR3_IMAGING_SCREEN_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
out=$base/analysis/mhongoose_dr3_photometry_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools "$inputs" | tar xf -
cmp "$inputs/photometry.csv" "$s4g/photometry.csv"
(cd "$s4g"; sha256sum --strict --status -c "$out/$inputs/s4g.sha256")
sha256sum job.sbatch revision.txt "$inputs/"*.csv "$inputs/s4g.sha256" "$screen/artifacts.sha256" > inputs.sha256
if (( ${#co_files[@]} )); then
    (cd "$co_dir"; sha256sum --strict --status -c "$out/$inputs/ngc1672_co.sha256")
    sha256sum "${co_files[@]}" "$inputs/ngc1672_co.sha256" >> inputs.sha256
    geometry+=(--ngc1672-outer-co "${co_files[@]}")
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/mhongoose_dr3_photometry.py \
    "$project/data/mhongoose/dr3_$mode" "$s4g" "$inputs/$manifest" "$inputs/targets.csv" \
    "$inputs/photometry.csv" "$screen/summary.csv" light.json --config "${mode}_t00" "${geometry[@]}"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 light.json > artifacts.sha256
printf 'MHONGOOSE_DR3_PHOTOMETRY_VERIFIED\n' > COMPLETE
