#!/bin/bash
#SBATCH --job-name=rar-ddo154-1998
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_1998_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_1998_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
data=$project/data/hoffman2001
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full revision}
test "$#" = 1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo154_hoffman.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 16777216
root=$base/analysis/ddo154_1998_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/results/ddo154_hoffman2001/inputs.sha256" > source.sha256
git -C "$repo" show "$rev:provenance/tools/ddo154_hoffman.py" > ddo154_hoffman.py
(cd "$data" && sha256sum -c --status "$root/source.sha256")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -B ddo154_hoffman.py "$data"
(cd "$data" && sha256sum -c --status "$root/source.sha256")
sha256sum source.sha256 revision.txt job.sbatch ddo154_hoffman.py candidates.json > results.sha256
sha256sum -c --status results.sha256
echo CANDIDATES_REQUIRE_REVIEW > COMPLETE
