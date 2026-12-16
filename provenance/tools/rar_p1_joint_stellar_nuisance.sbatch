#!/bin/bash
#SBATCH --job-name=rar-p1-joint-ml
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_joint_ml_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_joint_ml_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the full committed revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p1_joint_stellar_nuisance.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 268435456
out=$base/analysis/rar_p1_joint_ml_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
cp "$0" job.sbatch
printf '%s\n' 'Fixed NGC 7793 source fields, 256 and 512 grids, seven stellar masses. No full snapshots or backups. Reserve 256 MiB.' > policy.txt
for f in rar_p1_joint_stellar_nuisance rar_p1_halo_nuisance rar_ring_projection ngc2403_fr02_periodic_boxes; do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
for f in rings.json; do git -C "$repo" show "$rev:provenance/results/rar_ring_projection_1759026/$f" > "$f"; done
for f in calibration.json profiles.json source_contract.json star_profile_code.dat hi_profile_code.dat; do
    git -C "$repo" show "$rev:provenance/results/rar_p1_stellar_1760923/$f" > "$f"
done
sha256sum --status -c - <<'HASH'
243a46e3420fe8e10722bfd2804176db4c7041d9af06d330228796ab42a5b277  rings.json
e76333416397d787231e50e3f8280c12b5fc33fbeb6092f6fb3ae1afeb1672bb  calibration.json
e37f62ab0c7e97f1af9d6b4fb881b36b63cbe4124d57589fd88c8c47ede51324  source_contract.json
3334bb648b2e9d78a6276e57a0800084fd28a6752afee795b2cc4ace5b6f7978  star_profile_code.dat
043212e0bfc0dc43fc05c54404682893a9d5ad7dd6ddc40f6eb403fbdaef0748  hi_profile_code.dat
HASH
sha256sum *.py *.dat *.json *.txt job.sbatch > inputs.sha256
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONNOUSERSITE=1
/home/kjhan/miniconda3/bin/python -sB rar_p1_joint_stellar_nuisance.py > analysis.log
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 fields.json results.json analysis.log > artifacts.sha256
printf '%s\n' VERIFIED > COMPLETE
