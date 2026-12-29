#!/bin/bash
#SBATCH --job-name=rar-iv-path
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_path_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_path_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_path.sbatch)
out=$base/analysis/iv_path_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$mode. Read pressure, forces and gas histories only. No simulation output." >policy.txt
for f in iv_path iv_history g451_contrast; do show "tools/$f.py" >"$f.py"; done
parent(){
    local dir=$1
    test ! -e "$dir/FAILED"
    grep -Fxq "$2" "$dir/COMPLETE"
    (cd "$dir"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    sha256sum "$dir/artifacts.sha256" >>parents.sha256
}
reference=$base/analysis/iv_history_1895094
parent "$reference" IV_HISTORY_VERIFIED_ramp
(cd "$reference"; sha256sum --strict --status -c parents.sha256)
ln -s "$reference" reference
trial=$base/runs/iv_ramp_1895121
parent "$trial" IV_RAMP_VERIFIED_first
cmp "$trial/artifacts.sha256" <(show results/iv_ramp_1895121/artifacts.sha256)
ln -s "$trial" trial
case $mode in
    check)
        ln -s "$reference/source" source
        for tag in weak fast slow; do
            parent "$(readlink -f "source/$tag")" IV_RAMP_VERIFIED_20myr
        done ;;
    compare)
        check=$base/analysis/iv_path_${3:?}
        parent "$check" IV_PATH_VERIFIED_check
        for f in job.sbatch *.py; do cmp "$f" "$check/$f"; done
        mkdir source
        for pair in fast:1895126 slow:1895127 weak:1895128; do
            tag=${pair%:*}
            src=$base/runs/iv_ramp_${pair#*:}
            parent "$src" IV_RAMP_VERIFIED_20myr
            grep -Fxq "$tag 400" "$src/history.in"
            for f in job.sbatch build.sha256 iv_account.py iv_ramp.py iv_live.py; do cmp "$src/$f" "$trial/$f"; done
            for f in ic/ic_{d,u,v,w,p} star_profile_code.dat seed.json effective.nml; do
                cmp "$src/$f" "$reference/source/$tag/$f"
            done
            ln -s "$src" "source/$tag"
        done ;;
    *) exit 2 ;;
esac
sha256sum job.sbatch *.txt *.py parents.sha256 >inputs.sha256
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export MPLBACKEND=Agg MPLCONFIGDIR="$out/mpl" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB iv_path.py "$mode"
sha256sum --strict --status -c parents.sha256 inputs.sha256
extra=()
if [[ $mode == check ]]; then
    cmp summary.json reference/summary.json
    cmp profiles.csv reference/profiles.csv
else
    extra=(outer.csv convergence.json evolution.pdf evolution.png)
fi
sha256sum job.sbatch policy.txt revision.txt parents.sha256 inputs.sha256 summary.json profiles.csv response.pdf response.png "${extra[@]}" >artifacts.sha256
echo "IV_PATH_VERIFIED_$mode" >COMPLETE
