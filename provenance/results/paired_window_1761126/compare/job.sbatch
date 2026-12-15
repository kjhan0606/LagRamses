#!/bin/bash
#SBATCH --job-name=rar-fft128-cmp
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_fft128_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_fft128_compare_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_fft128_compare.sbatch")
fine=${2:?fine root}
digest=${3:?checksum}
[[ $fine =~ ^/gpfs/kjhan/RAR_QUMOND/runs/paired_fft128_[0-9]+_[a-f0-9]{8}$ && $digest =~ ^[0-9a-f]{64}$ ]]
(cd "$fine";echo "$digest  stage.sha256" |sha256sum -c --status)
medium=$(cat "$fine/reference.txt")
test "$medium" = /gpfs/kjhan/RAR_QUMOND/runs/paired_fft_1760792_b5f44214
for root in "$medium" "$fine";do
   (cd "$root"
    sha256sum --status -c stage.sha256 parents.sha256
    for branch in gate qumond newtonian;do
        grep -Fxq FFT_RUN_VERIFIED "$branch/COMPLETE"
        sha256sum --status -c "$branch"/{artifacts,raw,inputs}.sha256
    done)
done
archive=$base/analysis/paired_replay15_1760639
(cd "$archive"
 echo 'e5209ae4b6067f45e14529e051f93119af1abc06ae902c2a3a980ffb199dd7ff  artifacts.sha256'|sha256sum --status -c
 sha256sum --status -c artifacts.sha256 inputs.sha256)
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
out=$base/analysis/paired_fft128_compare_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/paired_fft128_compare.py" > paired_fft128_compare.py
sha256sum "$archive"/{extended_32.npz,extended_64.npz,endpoint.csv} \
    "$medium"/{stage.sha256,*/artifacts.sha256,*/density.npz} \
    "$fine"/{stage.sha256,*/artifacts.sha256,*/density.npz} > parents.sha256
sha256sum job.sbatch revision.txt paired_fft128_compare.py parents.sha256 > inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1
/home/kjhan/miniconda3/bin/python -EB paired_fft128_compare.py "$archive" "$medium" "$fine" > summary.json
test "$(wc -l < bands.csv)" = 25
test -s summary.json
sha256sum -c --status inputs.sha256 parents.sha256
sha256sum inputs.sha256 summary.json bands.csv > artifacts.sha256
echo THREE_MESH_COMPARISON_VERIFIED > COMPLETE
