#!/bin/bash
#SBATCH --job-name=rar-pilot-alg
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_pilot_algebraic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_pilot_algebraic_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full RAR commit}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/rar_pilot_algebraic.sbatch")
root=$base/analysis/rar_pilot_algebraic_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
git -C "$repo" archive "$revision" provenance/tools/rar_pilot_algebraic.py provenance/results/{rar_pilot_mesh_1753368/terms.csv,ngc2403_table2_1751183/mesh_0.{5,7}.json,ngc2403_bend_data_1749496/bends.json,ddo154_observed_1778230/rings.csv,ddo154_force_grid_1753354/ring_fields.json,ddo154_force_grid_1749719/bends.json,ddo154_algebraic_1778186/summary.json,rar_pilot_curvature_1758956/profile.json,ngc7793_bend_data_1749720/bends.json} | tar -x
echo "$revision" > revision.txt
cp "$0" job.sbatch
sha256sum provenance/tools/*.py provenance/results/*/* > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB provenance/tools/rar_pilot_algebraic.py > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 pairs.csv joint.csv report.txt > artifacts.sha256
echo PILOT_ALGEBRAIC_COMPLETE > COMPLETE
