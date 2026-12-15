#!/bin/bash
#SBATCH --job-name=ddo133-axisscore
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_axisscore_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_axisscore_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_axisscore.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_axisscore_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'DDO 133 mock harmonics only. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/ddo133_c1lib.py | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
data=$base/ddo133_quadnoise_1754679/products/mock.npz
echo "954032b095f360e1599bc28cb8082b9895d1b93992ca2a0b38e71070fb29ef42  $data" > parents.sha256
prior=$base/ddo133_c1mock_1756991
(cd "$prior"; grep -Fxq DDO133_C1MOCK_COMPLETE COMPLETE; sha256sum -c --status artifacts.sha256)
original=$base/ddo133_c1parts_1757018
replay=$base/ddo133_c1mid_1757231
held=$base/ddo133_axisgrid_1757302
(cd "$original"; grep -Fxq DDO133_C1PARTS_COMPLETE COMPLETE; sha256sum -c --status artifacts.sha256)
(cd "$replay"; grep -Fxq DDO133_C1MID_COMPLETE COMPLETE; sha256sum -c --status artifacts.sha256)
(cd "$held"; grep -Fxq DDO133_AXISGRID_COMPLETE COMPLETE; grep -Fxq 04fedc02adf5cc4f2faa7675d5e1d30cf0efb293 revision.txt; sha256sum -c --status artifacts.sha256)
sha256sum "$replay"/products/{summary,folds}.csv "$held/products/held.npz" "$original/products/summary.csv" "$prior/products/decisions.csv" >> parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_c1lib.py "$data" "$prior/products/decisions.csv" reproduced "$original/products/summary.csv" --midpoints > replay.log
for file in summary.csv folds.csv; do cmp "reproduced/$file" "$replay/products/$file"; done
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_c1lib.py "$data" "$prior/products/decisions.csv" products "$original/products/summary.csv" --held "$held/products/held.npz" > summary.txt
sha256sum -c --status parents.sha256
prior_score=$base/ddo133_heldscore_1757267
(cd "$prior_score"; grep -Fxq DDO133_HELDSCORE_COMPLETE COMPLETE; sha256sum -c --status artifacts.sha256)
for file in summary.csv folds.csv; do
    grep -E ',(q|sphere|two|a-30_s-30),' "products/$file" | sed 's/,a-30_s-30,/,twist,/' | cmp - <(tail -n +2 "$prior_score/products/$file")
done
sha256sum "$prior_score"/products/{summary,folds}.csv >> parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_AXISSCORE_COMPLETE > COMPLETE
