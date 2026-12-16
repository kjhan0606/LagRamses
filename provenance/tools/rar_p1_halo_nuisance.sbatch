#!/bin/bash
#SBATCH --job-name=rar-p1-halo-nuisance
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_halo_nuisance_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_halo_nuisance_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the full analysis revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p1_halo_nuisance.sbatch")
out=$base/analysis/rar_p1_halo_nuisance_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" -- provenance/tools/{rar_p1_halo_nuisance.py,rar_ring_projection.py} \
    provenance/results/{rar_ring_projection_1759026/{rings,distances}.json,rar_p1_stellar_1760923/calibration.json} | tar -xf -
cat > inputs.sha256 <<'SHA'
243a46e3420fe8e10722bfd2804176db4c7041d9af06d330228796ab42a5b277  provenance/results/rar_ring_projection_1759026/rings.json
16c898ee82ee491eba1f0965546cc298e657eff060963d4f7f210e3d8a25c543  provenance/results/rar_ring_projection_1759026/distances.json
e76333416397d787231e50e3f8280c12b5fc33fbeb6092f6fb3ae1afeb1672bb  provenance/results/rar_p1_stellar_1760923/calibration.json
SHA
sha256sum job.sbatch revision.txt provenance/tools/*.py >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH -u PYTHONHOME /home/kjhan/miniconda3/bin/python -sB \
    provenance/tools/rar_p1_halo_nuisance.py
sha256sum --strict --status -c inputs.sha256
sha256sum results.json inputs.sha256 > artifacts.sha256
printf '%s\n' VERIFIED > COMPLETE
