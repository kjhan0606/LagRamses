#!/bin/bash
#SBATCH --job-name=rar-zoom-gasmass
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_first_mass_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_first_mass_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?analysis revision}
sample=${2:?control or g451}
case "$sample" in
    control) l=peak_qpp_p3_epoch_l_1793175; q=peak_qpp_p3_epoch_q_1793174; level=14; marker=QPP_P3_EPOCH_VERIFIED ;;
    g451) l=g451_first_l_1801736; q=g451_first_q_1801737; level=12; marker=G451_INITIAL_STEP_VERIFIED ;;
    *) exit 2 ;;
esac
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_first_mass.sbatch")
out=$base/analysis/zoom_first_mass_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
printf '%s\n' "$sample" >sample.txt
for script in provenance/tools/{g451_first_audit,lcdm_g434_trace_density}.py tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py; do
    git -C "$repo" show "$rev:$script" > "${script##*/}"
done
for model in l q; do
    folder=$base/runs/${!model}
    grep -Fxq "$marker $model" "$folder/COMPLETE"
    files=("$folder"/{COMPLETE,revision.txt,summary.json,rank_0.log} "$folder/ic$level"/{ic_deltab,ic_refmap})
    if [[ $sample == g451 ]]; then files+=("$folder/capacity.json"); fi
    sha256sum "${files[@]}" >> sources.sha256
    /home/kjhan/miniconda3/bin/python -sB - "$model" "$folder" "$sample" >"$model.json" <<'PY'
from pathlib import Path
import json, sys
from g451_first_audit import audit
model, folder, sample = sys.argv[1:]
args = {"control" if sample == "control" else "run": Path(folder)}
print(json.dumps(audit(model, **args), indent=2, allow_nan=False))
PY
done
sha256sum --strict --status -c sources.sha256
sha256sum *.py job.sbatch revision.txt sample.txt sources.sha256 {l,q}.json > artifacts.sha256
echo ZOOM_TAGGED_GAS_MASS_VERIFIED > COMPLETE
