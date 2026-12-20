#!/bin/bash
#SBATCH --job-name=rar-ddo154-shells
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ddo154_split_fit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ddo154_split_fit_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ddo154_split_fit.sbatch")
out=$base/peak_ddo154_split_fit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read existing ring averages only. No simulations, snapshots or backups." > policy.txt
for name in peak_ddo154_split_fit peak_ddo154_split_plot;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
case "$2" in
    base) id=1793543;spacing=1792345 ;;
    fine) id=1793541;spacing=1792491 ;;
    *) exit 2 ;;
esac
source_dir=$base/peak_ddo154_split_$id
(cd "$source_dir"
 grep -Fxq DDO154_SPLIT_VERIFIED COMPLETE
 grep -Fxq 405fc41a67d117583870103bbd87a28d42624f86 revision.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$source_dir/summary.json" split.json
sha256sum job.sbatch revision.txt *.py split.json "$source_dir/artifacts.sha256" > inputs.sha256
for item in geometry spacing; do
    n=1792366
    if [[ $item == spacing ]];then n=$spacing;fi
    d=$base/peak_ddo154_rings_$n
    (cd "$d";grep -Fxq DDO154_STATIC_RINGS_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$d/measurement.json" "$item.json"
    sha256sum "$item.json" "$d/artifacts.sha256" >>inputs.sha256
done
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export MPLCONFIGDIR=$out/mpl OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB peak_ddo154_split_fit.py > report.txt
/home/kjhan/miniconda3/bin/python -IsB peak_ddo154_split_plot.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 report.txt fits.json difference.{pdf,png} > artifacts.sha256
echo DDO154_SPLIT_FITS_VERIFIED > COMPLETE
