#!/bin/bash
#SBATCH --job-name=rar-fdm-seed-phase
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_seed_phase_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_seed_phase_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
tool=provenance/tools/fdm_amr_seed_phase
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
out=$base/analysis/fdm_amr_seed_phase_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Read two existing initial wave snapshots. Zero new snapshots and backups.' > output_policy.txt
git -C "$repo" archive "$rev" provenance/tools/{fdm_amr_seed_phase,analyze_qumond_spherical_reference,rar_zoom_source,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
patch=$base/runs/fdm_amr_composite_native_1766242
reference=$base/runs/fdm_amr_uniform_reference_1766179
files=(output_00001/data_00001.h5 output_00001/dm_run_provenance_00001.txt)
for case in composite_wave uniform; do
    root=$patch
    if [[ $case == uniform ]]; then root=$reference; fi
    for file in "${files[@]}"; do
        read -r digest < <(awk -v name="$case/$file" '$2==name {print $1}' "$root/artifacts.sha256")
        printf '%s  %s\n' "$digest" "$root/$case/$file"
    done
done > snapshots.sha256
sha256sum --strict --status -c snapshots.sha256
sha256sum job.sbatch revision.txt output_policy.txt snapshots.sha256 provenance/tools/*.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" \
    "$patch/composite_wave/${files[0]}" "$reference/uniform/${files[0]}" > phase.json
sha256sum --strict --status -c inputs.sha256
sha256sum phase.json inputs.sha256 > artifacts.sha256
printf 'FDM_AMR_SEED_PHASE_MEASURED\n' > COMPLETE
