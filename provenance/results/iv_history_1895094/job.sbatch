#!/bin/bash
#SBATCH --job-name=rar-iv-history
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_history_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_history.sbatch)
out=$base/analysis/iv_history_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Use $mode profiles and logs only. No time evolution or snapshots." >policy.txt
for tool in iv_history g451_contrast; do show "tools/$tool.py" >"$tool.py"; done
case "$mode" in
    jump)
        src=$base/runs/iv_eq20_1894903
        grep -Fxq IV_EQ20_VERIFIED "$src/COMPLETE"
        cmp "$src/artifacts.sha256" <(show results/iv_eq20_1894903/artifacts.sha256)
        (cd "$src"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        sha256sum "$src/artifacts.sha256" >parents.sha256
        ln -s "$src" source ;;
    ramp)
        test "${3:?}" != "$SLURM_JOB_ID"
        trial=$base/analysis/iv_history_$3
        grep -Fxq IV_HISTORY_VERIFIED_jump "$trial/COMPLETE"
        (cd "$trial"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        cmp "$trial/iv_history.py" iv_history.py
        cmp "$trial/job.sbatch" job.sbatch
        mkdir source
        for pair in fast:1895065 slow:1895066 weak:1895067; do
            tag=${pair%:*}
            src=$base/runs/iv_ramp_${pair#*:}
            grep -Fxq IV_RAMP_VERIFIED_20myr "$src/COMPLETE"
            grep -Fxq "$tag 200" "$src/history.in"
            cmp "$src/job.sbatch" <(show tools/iv_ramp.sbatch)
            cmp "$src/build.sha256" <(show results/iv_ramp_1895061/build.sha256)
            cmp "$src/effective.nml" <(show results/iv_live_1894557/weak/effective.nml)
            cmp "$src/iv_ramp.py" <(show tools/iv_ramp.py)
            (cd "$src"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
            sha256sum "$src/artifacts.sha256" >>parents.sha256
            ln -s "$src" "source/$tag"
        done
        for tag in fast slow; do
            for f in ic/ic_{d,u,v,w,p} star_profile_code.dat seed.json; do cmp "source/$tag/$f" "source/weak/$f"; done
        done ;;
    *) exit 2 ;;
esac
sha256sum job.sbatch *.txt *.py parents.sha256 >inputs.sha256
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export MPLBACKEND=Agg MPLCONFIGDIR="$out/mpl" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB iv_history.py "$mode"
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 parents.sha256 profiles.csv summary.json response.pdf response.png >artifacts.sha256
echo "IV_HISTORY_VERIFIED_$mode" >COMPLETE
