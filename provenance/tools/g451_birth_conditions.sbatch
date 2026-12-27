#!/bin/bash
#SBATCH --job-name=rar-g451-birth
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_birth_conditions_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_birth_conditions_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
[[ "$rev" =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_birth_conditions.sbatch")
out=$base/analysis/g451_birth_conditions_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_birth_conditions ramses_snapshot_units; do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
prior=g451_region_history_1860287
git -C "$repo" show "$rev:provenance/results/$prior/artifacts.sha256" >history.sha256
cmp "$base/analysis/$prior/artifacts.sha256" history.sha256
(cd "$base/analysis/$prior"
 grep -Fxq G451_REGION_HISTORY_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
for f in snapshots.txt region_history.json; do
    cp "$base/analysis/$prior/$f" .
    grep -F "  $f" history.sha256 | sha256sum --strict --status -c -
done
cp "$base/analysis/$prior/inputs.sha256" sources.sha256
while read -r stage l q; do
    for path in "$l" "$q"; do
        [[ "$path" == "$base"/runs/g451_"$stage"_*/output_*/data_*.h5 ]]
        run=$(dirname "$(dirname "$path")")
        (cd "$run"
         grep -E '  (inputs|checkpoint)\.sha256$' artifacts.sha256 | sha256sum --strict --status -c -
         grep -E '  (effective\.nml|ramses_final3d)$' inputs.sha256 | sha256sum --strict --status -c -
         sha256sum --strict --status -c checkpoint.sha256)
        sha256sum "$run"/{inputs.sha256,effective.nml,ramses_final3d} >>decks.sha256
    done
done <snapshots.txt
sha256sum *.py job.sbatch revision.txt snapshots.txt sources.sha256 history.sha256 \
    decks.sha256 region_history.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_birth_conditions.py
sha256sum --strict --status -c inputs.sha256 sources.sha256 decks.sha256
sha256sum inputs.sha256 conditions.json revision.txt job.sbatch decks.sha256 >artifacts.sha256
echo G451_BIRTH_CONDITIONS_VERIFIED >COMPLETE
