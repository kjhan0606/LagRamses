#!/bin/bash
#SBATCH --job-name=rar-ic1954-blind
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=72G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_blind_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_blind_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
mode=${2:-baseline}
case "$mode" in
    baseline) options=() ;;
    frame) options=(--stellar-frame) ;;
    angular) options=(--spatial --extension) ;;
    spatial) options=(--spatial) ;;
    extension) options=(--extension) ;;
    *) exit 2 ;;
esac
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ic1954_blind.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
out=$base/ic1954_blind_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf "%s\n" "$mode" > mode.txt
printf '%s\n' 'Static force solve. Zero snapshots and backups. Only intensity maps and photometry.' "free_bytes=$free" > output_policy.txt
data=$project/data/mhongoose
inputs=provenance/results/mhongoose_dr3_screen_inputs
register=provenance/results/ic1954_blind_inputs
parent=provenance/results/mhongoose_dr3_photometry_1765694
git -C "$repo" archive "$rev" provenance/tools "$inputs" "$register" "$parent" | tar -xf -
(cd "$parent"; grep -Fxq MHONGOOSE_DR3_PHOTOMETRY_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
(cd "$data/dr3_s4g"; sha256sum --strict --status -c "$out/$inputs/s4g.sha256")
(cd "$data/dr3_co"; sha256sum --strict --status -c "$out/$register/co.sha256")
sha256sum revision.txt mode.txt output_policy.txt job.sbatch "$inputs/"*.csv "$inputs/s4g.sha256" \
    "$register/co.sha256" "$parent/artifacts.sha256" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/ic1954_blind.py \
    "$data" "$inputs" "$parent/light.json" "$data/dr3_co/ic1954_12m+7m+tp_co21_broad_mom0.fits" predictions "${options[@]}"
if [[ $mode == extension || $mode == frame ]]; then
    prior=provenance/results/ic1954_blind_1765710_1765715/force/predictions
    git -C "$repo" archive "$rev" "$prior" | tar -xf -
    for f in predictions.csv matching.csv report.json; do
        cmp "predictions/$f" "$prior/$f"
        sha256sum "$prior/$f" >> inputs.sha256
    done
fi
if [[ $mode == angular || $mode == frame ]]; then
    cases=(predictions_cases/case_*)
    count=24
    if [[ $mode == frame ]];then count=20;fi
    test "${#cases[@]}" = "$count"
    for d in "${cases[@]}";do
        (cd "$d";sha256sum --strict --status -c case.sha256)
    done
    for table in predictions_cases/case_001/*.csv;do
        name=${table##*/}
        { head -n1 "$table";tail -q -n+2 predictions_cases/case_*/"$name"; } | cmp - "predictions/$name"
    done
    sha256sum predictions_cases/case_*/case.sha256 >> inputs.sha256
fi
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 predictions/* > artifacts.sha256
printf 'IC1954_BLIND_PREDICTIONS_COMPLETE\n' > COMPLETE
