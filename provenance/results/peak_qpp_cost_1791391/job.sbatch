#!/bin/bash
#SBATCH --job-name=rar-qpp-cost
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_cost_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_cost_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
root=/gpfs/kjhan/RAR_QUMOND/analysis/peak_qpp_cost_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_qpp_cost.sbatch")
cp "$0" job.sbatch
echo "$1" >revision.txt
build=/gpfs/kjhan/RAR_QUMOND/builds/astra_sequential_seed_build_1782859
for name in units cooling_module; do
    grep -F -- "-c ../patch/cuRamses/$name.f90 -o $name.o" "$build/make.log" >>unit_build.txt
    cmp "$build/source/patch/cuRamses/$name.f90" <(git -C "$repo" show "c457998ace4241202918e62e8348244ed976f9fa:patch/cuRamses/$name.f90")
done
grep -E '::(X|rhoc|mH) ' "$build/source/patch/cuRamses/cooling_module.f90" >>unit_build.txt
for f in peak_qpp_cost peak_runtime_projection lcdm_g434_holdback; do
    git -C "$repo" show "$1:provenance/tools/$f.py" >"$f.py"
done
git -C "$repo" show "$1:provenance/results/peak_zoom_sparc_1775022/mass.json" >mass.json
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EsB peak_qpp_cost.py >summary.json
sha256sum job.sbatch revision.txt unit_build.txt *.py mass.json summary.json eligibility.csv steps.tsv >artifacts.sha256
echo QPP_CONDITIONAL_COST_VERIFIED > COMPLETE
