#!/bin/bash
#SBATCH --job-name=rar-ddo154-view
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ddo154_view_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ddo154_view_%j.err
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
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ddo154_view.sbatch")
out=$base/peak_ddo154_view_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read static DDO 154 potential gradients only. No snapshots or backups." > policy.txt
for name in disc_linear_response peak_ddo154_rings peak_ddo154_split peak_ddo154_los peak_ddo154_trace peak_ddo154_view;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:provenance/results/ddo154_force_grid_1753354/ring_fields.json" > rings.json
git -C "$repo" show "$rev:provenance/results/peak_ddo154_los_1793825/response.json" > response.json
test "$(df -B1 --output=avail . | tail -1)" -gt 1073741824
git -C "$repo" show "$rev:provenance/results/peak_ddo154_trace_1793839/trajectories.json" > trajectories.json
export MPLCONFIGDIR="$out/mpl"
sha256sum job.sbatch revision.txt *.py rings.json response.json trajectories.json > inputs.sha256
ids=(1792490)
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
"$py" -sB peak_ddo154_view.py "${dirs[@]}" >report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 report.txt common.json third.pdf third.png >artifacts.sha256
echo DDO154_COMMON_VIEW_MEASURED > COMPLETE
