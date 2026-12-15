#!/bin/bash
#SBATCH --job-name=rar-ngc2403-t2
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=256G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_table2_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_table2_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass a full Git revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc2403_table2_mesh.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
out=$base/analysis/ngc2403_table2_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf 'static symmetric fields only, 256 kpc, no dumps or backups, reserve 256 MiB, free_bytes=%s\n' "$free" > output_policy.txt
git -C "$repo" archive "$rev" \
    provenance/tools/{ngc2403_table2_mesh,ngc2403_fr02_periodic_boxes,ngc2403_frozen_bends,ngc2403_cpu512_radial_holdout,ngc2403_gap_scan,ngc2403_external_halo,ngc2403_radial_contrast}.py \
    provenance/tools/{rar_zoom_equal_gbar,rar_zoom_matched_rar,rar_zoom_force_convergence}.py \
    provenance/results/ngc2403_external_halo_1324385/{halo,rings}.csv \
    provenance/results/ngc2403_ml_newton_1284238/summary.json \
    provenance/results/ngc2403_bend_data_1749496/bends.json \
    provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/{source_contract.json,star_profile_code.dat,hi_profile_code.dat} | tar -x
sha256sum job.sbatch revision.txt output_policy.txt provenance/tools/*.py provenance/results/*/*.* provenance/results/*/gate512/* > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
srun --ntasks=1 --cpu-bind=cores env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/ngc2403_table2_mesh.py "$SLURM_CPUS_PER_TASK" > analysis.log
sha256sum -c --status inputs.sha256
sha256sum mesh_0.5.json mesh_0.7.json analysis.log inputs.sha256 > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo NGC2403_TABLE2_MESH_COMPLETE > COMPLETE
