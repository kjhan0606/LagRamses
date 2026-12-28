#!/bin/bash
#SBATCH --job-name=rar-g451-energy
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_energy_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_energy_audit_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
[[ "$rev" =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_energy_audit.sbatch)
out=$base/analysis/g451_energy_audit_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_thermal g451_energy_audit ramses_snapshot_units lcdm_g205_spatial_refinement_z49; do
    show "provenance/tools/$f.py" >"$f.py"
done
for f in check_grafic_zoom_reader.py check_qumond_cosmo_step.py; do show "tests/$f" >"$f"; done
prior=g451_region_history_1860287
show "provenance/results/$prior/artifacts.sha256" >selection.sha256
for f in snapshots.txt parent_cells.csv.gz region_history.json; do
    show "provenance/results/$prior/$f" >"$f"
    grep -F "  $f" selection.sha256 | sha256sum --status --strict -c -
done
show "provenance/results/$prior/inputs.sha256" >sources.sha256
grep "  $base/runs/g451_" sources.sha256 | sha256sum --strict --status -c -
while read -r stage l q; do
    for path in "$l" "$q"; do
        [[ "$path" == "$base"/runs/g451_"$stage"_*/output_*/data_*.h5 ]]
        run=$(dirname "$(dirname "$path")")
        (cd "$run"
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
         grep -E '  (effective\.nml|ramses_final3d)$' inputs.sha256 | sha256sum --strict --status -c -
         grep -F '  rank_0.log' logs.sha256 | sha256sum --strict --status -c -)
        sha256sum "$run"/{rank_0.log,inputs.sha256,effective.nml,logs.sha256} >>decks.sha256
    done
done <snapshots.txt
live=$base/runs/g451_step621_q_1804835
echo "$live" >current.txt
grep -Fxq b5ace98b12f179c2001c85749f9c21247d74d39c "$live/revision.txt"
(cd "$live"; sha256sum --strict --status -c inputs.sha256)
sha256sum "$live"/{revision.txt,inputs.sha256,effective.nml} >>decks.sha256
sha256sum *.py *.csv.gz snapshots.txt region_history.json current.txt \
    revision.txt job.sbatch decks.sha256 sources.sha256 selection.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_energy_audit.py
sha256sum --strict --status -c inputs.sha256 decks.sha256
sha256sum job.sbatch revision.txt inputs.sha256 decks.sha256 snapshots.txt \
    paired.json ledger.json >artifacts.sha256
echo G451_ENERGY_VERIFIED >COMPLETE
