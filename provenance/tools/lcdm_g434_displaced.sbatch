#!/bin/bash
#SBATCH --job-name=rar-g434-cic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_cic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_cic_%j.err
set -euo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
src=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
dest=$base/analysis/g434_cic_$SLURM_JOB_ID
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/lcdm_g434_displaced.sbatch")
grep -Fxq Z99_GROUP434_IC_AND_RAW_FIELD_COMPARISON_COMPLETE "$src/COMPLETE"
mkdir "$dest"
cd "$dest"
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in lcdm_g434_displaced.py lcdm_g434_trace_density.py; do
    git -C "$repo" show "$1:provenance/tools/$name" > "$name"
done
git -C "$repo" show "$1:provenance/results/lcdm_g434_enclosing_z99_1746560/reader_1746923/selected_inputs.sha256" |
    grep -E '  ics/level_(008/ic_deltab|012/ic_(refmap|posc[xyz]))$' > inputs.sha256
echo '20214427860cfe7d6eedee6456185441fd76142d21a85b8bdbf38968eed883b4  geometry_z99.json' >> inputs.sha256
echo '1baceffbdf185b3aa021cd148de1ce0efa226e29ff7972d50f7a22367ba8555b  g434/points.txt' >> inputs.sha256
test "$(wc -l < inputs.sha256)" = 7
(cd "$src"; sha256sum -c --status "$dest/inputs.sha256")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB lcdm_g434_displaced.py "$src" --cic > displaced.json
grep -q '"cic"' displaced.json
sha256sum job.sbatch revision.txt inputs.sha256 displaced.json > artifacts.sha256
echo G434_CIC_MASK_COMPLETE > COMPLETE
