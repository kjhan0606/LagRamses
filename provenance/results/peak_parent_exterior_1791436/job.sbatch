#!/bin/bash
#SBATCH --job-name=rar-exterior
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_exterior_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_exterior_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_exterior.sbatch")
out=$base/analysis/peak_parent_exterior_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
src=$base/analysis/peak_parent_exchange_1791420
(cd "$src"
 grep -Fxq 'PARENT_EXCHANGE_VERIFIED replay' COMPLETE
 grep -Fxq 150a99ef213f1d848cfa4b8d1c6c33136bd0724a revision.txt
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for b in q l;do
    ln -s "$(realpath "$src/$b")" "$b"
    (cd "$b";grep -Fxq "REFERENCE_EPOCH_VERIFIED $b" COMPLETE
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
cp "$src"/{pilot.tsv,exchange.csv,summary.json,parents.txt} .
cmp exchange.csv <(git -C "$repo" show "$rev:provenance/results/peak_parent_exchange_1791420/exchange.csv")
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
for name in peak_parent_exchange peak_uniform_force peak_reference_aperture_evolution \
    g434_matched_density lcdm_g434_mode_pairs rar_zoom_source analyze_qumond_spherical_reference \
    lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
    cmp "$name.py" "$src/$name.py"
done
git -C "$repo" show "$rev:provenance/tools/peak_parent_exterior.py" >peak_parent_exterior.py
sha256sum revision.txt job.sbatch *.py pilot.tsv exchange.csv summary.json parents.txt "$src/artifacts.sha256" \
    {q,l}/{inputs.sha256,artifacts.sha256,summary.json} >inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_parent_exterior.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 parents.txt pilot.tsv exterior.csv diagnostics.json >artifacts.sha256
echo PARENT_EXTERIOR_VERIFIED >COMPLETE
