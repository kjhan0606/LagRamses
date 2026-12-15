#!/bin/bash
#SBATCH --job-name=rar-q-seed-log
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_seed_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_seed_audit_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/qumond_seed_audit.sbatch")
[[ $2 =~ ^[0-9]+$ || $2 == limited_1753629 ]]
pair=$base/runs/qumond_seed_$2
(cd "$pair";grep -Fxq PAIR_EXECUTION_COMPLETE COMPLETE;sha256sum -c --status inputs.sha256;sha256sum -c --status results.sha256)
root=$base/runs/qumond_seed_audit_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
git -C "$repo" archive "$1" provenance/tools/{qumond_seed_audit,qumond_seed_remap,qumond_remap_stages,paired_composite,lcdm_g205_spatial_refinement_z49,rar_amr_remap_inventory,rar_native_particles}.py tests/{check_qumond_regrid_step,check_qumond_cosmo_step,check_qumond_cosmo_stellar,check_grafic_zoom_reader}.py | tar -x
printf 'audit=%s\npair=%s\n' "$1" "$pair" > revisions.txt
cp "$0" job.sbatch
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH="$root/tests"
/home/kjhan/miniconda3/bin/python -B provenance/tools/qumond_seed_audit.py "$pair" > summary.json
sha256sum summary.json revisions.txt job.sbatch > results.sha256
echo AUDITED > COMPLETE
