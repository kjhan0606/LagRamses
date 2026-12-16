#!/bin/bash
#SBATCH --job-name=rar-p1-ddo154-ml
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_ddo154_ml_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_ddo154_ml_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the full committed revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p1_ddo154_joint_nuisance.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 268435456
out=$base/analysis/rar_p1_ddo154_ml_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
cp "$0" job.sbatch
printf '%s\n' 'DDO 154 static fields, two gas heights, 256 and 512 grids and seven stellar ratios. No snapshots or backups. Reserve 256 MiB.' > policy.txt
for f in rar_p1_ddo154_joint_nuisance rar_p1_halo_nuisance rar_ring_projection ngc2403_fr02_periodic_boxes; do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
git -C "$repo" show "$rev:provenance/results/rar_ring_projection_1759026/rings.json" > rings.json
for f in source_contract.json star_profile_code.dat hi_profile_code.dat; do
    git -C "$repo" show "$rev:provenance/results/ddo154_fixed_source_inputs_20261202/$f" > "$f"
done
sha256sum --status -c - <<'HASH'
243a46e3420fe8e10722bfd2804176db4c7041d9af06d330228796ab42a5b277  rings.json
7b2c3a1f2eda5f867becafa9a41d555714d9d4e9defbb3d8fa70954ed4105a88  source_contract.json
1d171fe5c4e0e9ef076474f326a702d88cfb2858730a5c715b1bb204c9a78856  star_profile_code.dat
14293b2e6735c5dc5c17d6b580d495e5180b02c30a70a700a368679f221fb3e3  hi_profile_code.dat
HASH
sha256sum *.py *.dat *.json *.txt job.sbatch > inputs.sha256
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONNOUSERSITE=1
/home/kjhan/miniconda3/bin/python -sB rar_p1_ddo154_joint_nuisance.py > analysis.log
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 fields.json results.json analysis.log > artifacts.sha256
printf '%s\n' VERIFIED > COMPLETE
