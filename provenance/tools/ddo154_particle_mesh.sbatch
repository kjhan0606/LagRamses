#!/bin/bash
#SBATCH --job-name=rar-ddo154-cic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_particle_mesh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_particle_mesh_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo154_particle_mesh.sbatch)
out=$base/analysis/ddo154_particle_mesh_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
echo "Controlled CIC force experiment with synthetic dark matter. No retained particle data, snapshots or backups." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/ddo154_particle_mesh.py >task.py
show tools/ngc2403_fr02_periodic_boxes.py >solver.py
show results/ddo154_particle_noise_1798088/forecast.csv >forecast.csv
show results/ddo154_discrimination_1797981/weights.csv >weights.csv
show results/ddo154_discrimination_1797981/summary.json >bound.json
show results/peak_common_volume_1790840/summary.json >l.json
show results/peak_common_volume_1790843/summary.json >q.json
show results/ddo154_photometric_halo_20261203/summary.json >halo.json
show results/ddo154_algebraic_1778186/ring_fields.json >ring_fields.json
echo '38eabb5f0556a5b519613bf1e444ac3857054c641b9c1b09eab679b108e7bc4d  ring_fields.json' | sha256sum --strict -c -
echo '3794edc3375cd299186c69ba426a694d7898ba48c826ab48aabdd9552e176c68  weights.csv' | sha256sum --strict -c -
sha256sum job.sbatch revision.txt task.py solver.py forecast.csv policy.txt halo.json weights.csv bound.json ring_fields.json q.json l.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 summary.json task.py solver.py samples.csv >artifacts.sha256
echo DDO154_PARTICLE_MESH_VERIFIED >COMPLETE
