#!/bin/bash
#SBATCH --job-name=rar-birth-floor-map
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_birth_floor_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_birth_floor_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/peak_birth_floor_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_birth_floor.sbatch")
cp "$0" job.sbatch
echo "$1" >revision.txt
for file in peak_birth_floor peak_birth_fields lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$file.py" >"$file.py"
done
for job in 1791360 1791451; do
    if [[ $job = 1791360 ]]; then rev=9235371945f03bbbe421e09438e292a6d1a43b08
    else rev=8a9fef678e5b9e085c801c34019945f324c8dfb1;fi
    d=$base/runs/peak_birth_release_$job
    (cd "$d"
        grep -Fxq BIRTH_RELEASE_MEASURED COMPLETE
        grep -Fxq "$rev" revision.txt
        sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256
    )
    sha256sum "$d"/{logs.sha256,artifacts.sha256,inputs.sha256} >>sources.sha256
done
before=$base/runs/peak_birth_release_1791360
after=$base/runs/peak_birth_release_1791451
for mode in held early; do
    cmp "$after/$mode.nml" <(sed 's/^ rar_birth_level=7$/ rar_birth_level=6/' "$before/$mode.nml")
done
cmp <(grep -E '  (ic[345]/|ssp/|ramses_final3d$)' "$before/inputs.sha256") \
    <(grep -E '  (ic[345]/|ssp/|ramses_final3d$)' "$after/inputs.sha256")
test "$(grep -c '  ic[345]/' "$after/inputs.sha256")" -gt 10
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EsB peak_birth_floor.py >summary.json
sha256sum job.sbatch revision.txt sources.sha256 *.py changes.csv summary.json >artifacts.sha256
echo BIRTH_FLOOR_COMPARISON_VERIFIED >COMPLETE
