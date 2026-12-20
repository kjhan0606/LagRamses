#!/bin/bash
#SBATCH --job-name=rar-ddo154-rings
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ddo154_rings_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ddo154_rings_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
shift
test "$#" -gt 0
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ddo154_rings.sbatch")
out=$base/analysis/peak_ddo154_rings_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "DDO 154 static forces only. No hydro, snapshots or backups. Runs $*" > policy.txt
test "$(df -Pk . | awk 'NR==2 {print $4}')" -gt 1048576
git -C "$repo" show "$rev:provenance/tools/peak_ddo154_rings.py" > rings.py
git -C "$repo" show "$rev:provenance/results/ddo154_force_grid_1753354/ring_fields.json" > rings.json
sha256sum rings.py rings.json > inputs.sha256
dirs=()
for id in "$@"; do
    [[ $id =~ ^[0-9]+$ ]]
    d=$base/analysis/peak_ddo154_tide_$id
    (cd "$d"; grep -Fxq DDO154_STATIC_FIELDS_SOLVED COMPLETE; sha256sum --strict --status -c artifacts.sha256 planes.sha256)
    cmp "$d/deep.f90" <(git -C "$repo" show "$rev:provenance/tools/peak_ddo154_tide.f90")
    cmp "$d/curves.py" <(git -C "$repo" show "$rev:provenance/tools/peak_ddo154_tide.py")
    sha256sum "$d"/{artifacts.sha256,planes.sha256} >> inputs.sha256
    dirs+=("$d")
done
module purge
module load intel/compiler-rt/2025.3.0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB rings.py "${dirs[@]}" > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch policy.txt revision.txt inputs.sha256 report.txt measurement.json > artifacts.sha256
echo DDO154_STATIC_RINGS_MEASURED > COMPLETE
