#!/bin/bash
#SBATCH --job-name=rar-flux-exchange
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_density_exchange_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_density_exchange_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
test "$#" = 1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_density_exchange.sbatch")
out=$base/analysis/peak_density_exchange_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "Failed at line $LINENO" >&2' ERR
test "$(df -B1 --output=avail . | tail -1)" -gt 1073741824
cp "$0" job.sbatch
echo "$rev" > revision.txt
for file in peak_density_exchange peak_density_growth peak_seed_force_audit peak_eint_gate lcdm_g205_spatial_refinement_z49 \
            peak_exchange_continuity qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra; do
    git -C "$repo" show "$rev:provenance/tools/$file.py" > "$file.py"
done
git -C "$repo" show "$rev:provenance/results/peak_density_growth_1782601/summary.json" >reference.json
git -C "$repo" show "$rev:provenance/results/peak_velocity_interaction_1782436/sources.txt" >sources.txt
git -C "$repo" show "$rev:provenance/results/peak_velocity_interaction_1782436/inputs.sha256" >prior.sha256
while read -r label run; do
    ln -s "$base/runs/$run" "$label"
    (cd "$label"
     sha256sum --strict --status -c artifacts.sha256
     if [[ $label != l ]];then sha256sum --strict --status -c full.sha256;fi
     grep -E '  ic[0-9]+/' inputs.sha256 | sha256sum --strict --status -c -)
    sha256sum "$label"/{artifacts.sha256,COMPLETE,inputs.sha256} >>inputs.sha256
done < sources.txt
# Bind the five simulations to the earlier comparison, excluding that
# analysis's own Python sources and target file from this directory.
grep -E '  (q|n|qs|ns|l)/' prior.sha256 | sha256sum --strict --status -c -
test "$(grep -cE '  (q|n|qs|ns|l)/artifacts.sha256$' prior.sha256)" = 5
grep -Fxq REFERENCE_SERIES_VERIFIED q/COMPLETE
grep -Fxq REFERENCE_NEWTON_VERIFIED n/COMPLETE
grep -Fxq LCDM_REFERENCE_EARLY_VERIFIED l/COMPLETE
for m in q n; do
    grep -Fxq "SWAPPED_VELOCITY_VERIFIED $m" "${m}s/COMPLETE"
    cmp "$m/effective.nml" "${m}s/effective.nml"
    for label in "$m" "${m}s"; do
        cmp q/ramses_final3d "$label/ramses_final3d"
        grep -E '  ic[0-9]+/' "$label/inputs.sha256" > "$label.ic"
        test "$(wc -l < "$label.ic")" = 70
    done
done
sed 's/^ use_mond=.true.$/ use_mond=.false./' q/effective.nml | cmp - n/effective.nml
cmp q.ic n.ic
cmp qs.ic ns.ic
awk 'NR==FNR {old[$2]=$1; next}
    !($2 in old) {exit 1}
    old[$2]!=$1 {if ($2 !~ /\/ic_velb[xyz]$/) exit 1; n++}
    END {if (n!=21) exit 1}' q.ic qs.ic
sha256sum *.py job.sbatch revision.txt reference.json prior.sha256 sources.txt *.ic >> inputs.sha256
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u PYTHONPATH -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_density_exchange.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt sources.txt job.sbatch summary.json >artifacts.sha256
echo DENSITY_FLUX_EXCHANGE_VERIFIED >COMPLETE
