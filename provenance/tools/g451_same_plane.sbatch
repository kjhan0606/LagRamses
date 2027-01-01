#!/bin/bash
#SBATCH --job-name=rar-g451-same-plane
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_same_plane_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_same_plane_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/compiler/2025.3.0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_same_plane.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$base/analysis/g451_same_plane_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
for name in g451_same_plane g451_force_points g451_force_clock_check rar_zoom_ring_forces \
    ramses_snapshot_units rar_zoom_gas_rotation ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49; do
    show "tools/$name.py" >"$name.py"
done
pair=results/g451_pair_update_1899844
clock=results/g451_force_clock_pair_1900233
for name in measurements.json report.json snapshots.txt sources.sha256; do
    show "$pair/$name" >"$name"
done
show "$pair/grammar.sha256" | grep -E '  (measurements.json|report.json|snapshots.txt|sources.sha256)$' | sha256sum --strict -c -
show "$clock/report.json" >clock.json
show "$clock/rings8.csv" >rings8.csv
show "$clock/grammar.sha256" | grep -E '  (report.json|rings8.csv)$' | sed 's/  report.json$/  clock.json/' | sha256sum --strict -c -
show "$clock/parents.sha256" | grep '/g451_force_clock_1900095/inputs.sha256$' | sha256sum --strict -c -
(
    cd "$base/runs/g451_force_clock_1900095"
    grep '  geometry.json$' inputs.sha256 | sha256sum --strict -c -
    cp geometry.json "$out/lcdm_geometry.json"
)
sha256sum --strict --status -c sources.sha256
checks=()
for run in g451_extend_l_1804770 g451_extend_q_1804769; do
    (cd "$base/runs/$run"; sha256sum --strict -c checkpoint.sha256) >"$run.log" &
    checks+=("$!")
done
failed=0
for pid in "${checks[@]}"; do wait "$pid" || failed=1; done
(( failed == 0 ))
sha256sum *.py job.sbatch revision.txt measurements.json report.json snapshots.txt sources.sha256 \
    clock.json rings8.csv lcdm_geometry.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_same_plane.py >comparison.json
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum inputs.sha256 geometry.json checkpoint_sample.npy clock_cells.txt comparison.json g451_extend_*.log >artifacts.sha256
echo G451_SAME_PLANE_VERIFIED >COMPLETE
