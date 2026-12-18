#!/bin/bash
#SBATCH --job-name=rar-g434-seed
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_seed_sites_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_seed_sites_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_seed_sites.sbatch")

out=$base/analysis/g434_seed_sites_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
init=$base/initial_conditions
ln -s "$init/lcdm_g434_enclosing_z99_1746560" l
ln -s "$init/qumond_g434_zoom_ic_1762920" q
verified=$init/qumond_g434_zoom_ic_1763070
test "$(realpath "$verified/zoom")" = "$(realpath q/zoom)"
(cd "$verified"; grep -Fxq GROUP434_Z99_BARYON_DIAGNOSTIC_IC_VERIFIED COMPLETE;sha256sum --strict --status -c generation.sha256
grep -E '  zoom/ics/level_008/ic_(refmap|deltab)$' artifacts.sha256 | sha256sum --strict --status -c -)
(cd q;grep '  transfer_z99.dat$' inputs.sha256|sha256sum --strict --status -c -)
(cd l;grep -Fxq Z99_GROUP434_IC_AND_RAW_FIELD_COMPARISON_COMPLETE COMPLETE;sha256sum --strict --status -c reference_noise.sha256
grep -E '  (200/transfer_z99.dat|ics/level_008/ic_(refmap|deltab))$' artifacts.sha256 |sha256sum --strict --status -c -)
for lev in {8..12};do
    printf -v f 'g434/wnoise_%04d.bin' "$lev"
    test "$(realpath "q/zoom/$f")" = "$(realpath "l/$f")"
done
git -C "$repo" archive "$rev" provenance/tools/{g434_seed_sites,qumond_parent_spectra,lcdm_g434_music_replay,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
git -C "$repo" show "$rev:provenance/results/g434_local_sites_1778686/fields.npz" > fields.npz
sha256sum job.sbatch revision.txt fields.npz provenance/tools/*.py l/reference_noise.sha256 q/transfer_z99.dat l/200/transfer_z99.dat {q/zoom,l}/ics/level_008/ic_{deltab,refmap} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_seed_sites.py
sha256sum --strict --status -c inputs.sha256
for f in sites.csv bands.csv;do git -C "$repo" show "$rev:provenance/results/g434_seed_sites_1778720/$f" | cmp - "$f";done
sha256sum inputs.sha256 revision.txt job.sbatch sites.csv bands.csv covariance.csv > artifacts.sha256
echo G434_SEED_SITES_VERIFIED > COMPLETE
