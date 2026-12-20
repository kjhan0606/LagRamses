#!/bin/bash
#SBATCH --job-name=rar-ddo154-projection
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ddo154_companion_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ddo154_companion_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
py=/home/kjhan/miniconda3/bin/python
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ddo154_companion.sbatch")
out=$base/peak_ddo154_companion_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read static DDO 154 potential gradients only. No snapshots or backups." > policy.txt
for name in peak_ddo154_rings peak_ddo154_companion peak_ddo154_angular_floor;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:provenance/results/ddo154_force_grid_1753354/ring_fields.json" > rings.json
git -C "$repo" show "$rev:provenance/results/peak_ddo154_rings_1792345/measurement.json" > expected.json
sha256sum job.sbatch revision.txt *.py rings.json expected.json > inputs.sha256
ids=(1792330 1792331 1792364 1792365)
case "$2" in
    base) ;;
    fine) ids+=(1792490) ;;
    *) exit 2 ;;
esac
dirs=()
for id in "${ids[@]}";do
    d=$base/peak_ddo154_tide_$id
    (cd "$d"
     grep -Fxq DDO154_STATIC_FIELDS_SOLVED COMPLETE
     grep -Fxq c734f86eda8f4375487a821a4a6045fac4f98877 revision.txt
     cmp deep.f90 <(git -C "$repo" show "$rev:provenance/tools/peak_ddo154_tide.f90")
     sha256sum --strict --status -c artifacts.sha256 planes.sha256)
    sha256sum "$d"/{artifacts,planes}.sha256 >> inputs.sha256
    dirs+=("$d")
done
"$py" -sB peak_ddo154_rings.py "${dirs[0]}" "${dirs[1]}" > replay.txt
cmp measurement.json expected.json
"$py" -sB peak_ddo154_companion.py "${dirs[@]}" > report.txt
"$py" -sB peak_ddo154_angular_floor.py "${dirs[@]}" > angular.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 report.txt summary.json rings.csv angular.json angular.txt > artifacts.sha256
echo DDO154_PROJECTION_VERIFIED > COMPLETE
