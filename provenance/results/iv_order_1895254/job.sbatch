#!/bin/bash
#SBATCH --job-name=rar-iv-order
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_order_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_order_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_order.sbatch)
out=$base/analysis/iv_order_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Use $mode force and velocity profiles from completed runs only. No new snapshots." >policy.txt
for f in iv_order iv_path iv_history g451_contrast; do show "tools/$f.py" >"$f.py"; done
parent(){
    local dir=$1
    test ! -e "$dir/FAILED"
    grep -Fxq "$2" "$dir/COMPLETE"
    (cd "$dir"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum "$dir/artifacts.sha256" >>parents.sha256
}
for name in iv_frozen_1895230 iv_history_1895094; do
    cmp "$base/analysis/$name/artifacts.sha256" <(show "results/$name/artifacts.sha256")
done
ln -s "$base/analysis/iv_frozen_1895230" reference
ln -s "$base/analysis/iv_history_1895094" live
parent "$base/analysis/iv_frozen_1895230" IV_FROZEN_VERIFIED
parent "$base/analysis/iv_history_1895094" IV_HISTORY_VERIFIED_ramp
extra=()
case $mode in
    frozen) extra=(impulse.pdf impulse.png) ;;
    200|400)
        trial=$base/analysis/iv_order_${3:?}
        parent "$trial" IV_ORDER_VERIFIED_frozen
        for f in job.sbatch *.py; do cmp "$trial/$f" "$f"; done
        extra=(order.pdf order.png delta.csv)
        if [[ $mode == 200 ]]; then
            a=1895213; b=1895066
        else
            a=1895214; b=1895127
            old=$base/analysis/iv_order_${4:?}
            parent "$old" IV_ORDER_VERIFIED_200
            for f in job.sbatch *.py; do cmp "$old/$f" "$f"; done
            ln -s "$old" coarse
            extra+=(traces.csv)
        fi
        mkdir source
        for pair in cycle:$a slow:$b; do
            tag=${pair%:*}
            dir=$base/runs/iv_ramp_${pair#*:}
            parent "$dir" IV_RAMP_VERIFIED_20myr
            grep -Fxq "$tag $mode" "$dir/history.in"
            cmp "$dir/effective.nml" <(show results/iv_live_1894557/weak/effective.nml)
            ln -s "$dir" "source/$tag"
        done
        cmp source/cycle/build.sha256 <(show results/iv_ramp_1895211/build.sha256)
        cmp source/cycle/iv_ramp.py <(show tools/iv_ramp.py)
        if [[ $mode == 200 ]]; then
            cmp source/slow/artifacts.sha256 <(show results/iv_ramp_1895066/artifacts.sha256)
        else
            cmp source/slow/build.sha256 <(show results/iv_ramp_1895121/build.sha256)
        fi
        for f in ic/ic_{d,u,v,w,p} seed.json star_profile_code.dat; do cmp "source/slow/$f" "source/cycle/$f"; done ;;
    *) exit 2 ;;
esac
sha256sum job.sbatch *.txt *.py parents.sha256 >inputs.sha256
module purge
unset LD_LIBRARY_PATH PYTHONHOME PYTHONPATH PYTHONOPTIMIZE
export MPLBACKEND=Agg MPLCONFIGDIR="$out/mpl" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB iv_order.py "$mode"
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch inputs.sha256 revision.txt policy.txt parents.sha256 result.json "${extra[@]}" >artifacts.sha256
echo "IV_ORDER_VERIFIED_$mode" >COMPLETE
