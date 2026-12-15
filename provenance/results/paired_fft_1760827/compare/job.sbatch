#!/bin/bash
#SBATCH --job-name=rar-fft-compare
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_fft_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_fft_compare_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_fft_compare.sbatch")
root=${2:?stage}
digest=${3:?stage checksum}
[[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/paired_fft_[0-9]+_[a-f0-9]{8}$ && $digest =~ ^[0-9a-f]{64}$ ]]
cd "$root"
echo "$digest  stage.sha256" |sha256sum -c --status
sha256sum -c --status stage.sha256 parents.sha256
test "$(cat revision.txt)" = "$rev"
parent=$base/runs/paired_dense_1760211
(cd "$parent";sha256sum --status -c fields.sha256 stage.sha256 6/{qumond,newtonian}/raw.sha256)
built=$(cat build.txt)
(cd "$built";grep -Fxq FFT_BUILD_VERIFIED COMPLETE;sha256sum --status -c inputs.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
extract_code() {
    git -C "$repo" archive "$rev" -- provenance/tools/{paired_fft_verify,paired_growth,paired_harmonics,paired_response,paired_step_inventory,paired_first_step,paired_sonic,paired_mesh_audit}.py tests/qumond_parent_force.py |tar xf - -C "$1"
}
for name in gate newtonian qumond;do
   grep -Fxq FFT_RUN_VERIFIED "$name/COMPLETE"
   sha256sum --status -c "$name"/{artifacts,raw,inputs}.sha256
done
ref=$base/analysis/paired_replay15_1760639
(cd "$ref"
 grep -Fxq VERIFIED COMPLETE
 echo 'e5209ae4b6067f45e14529e051f93119af1abc06ae902c2a3a980ffb199dd7ff  artifacts.sha256'|sha256sum -c --status
 sha256sum -c --status artifacts.sha256 inputs.sha256)
out=$base/analysis/paired_fft_compare_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$root" > source.txt
extract_code .
sha256sum "$root"/{stage.sha256,*/artifacts.sha256,*/audit.json,*/density.npz} "$ref"/{artifacts.sha256,extended_64.npz,dense_64.npz} > parents.sha256
sha256sum job.sbatch revision.txt source.txt parents.sha256 provenance/tools/*.py tests/*.py > inputs.sha256
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1 PYTHONPATH="$out/tests"
/home/kjhan/miniconda3/bin/python -B provenance/tools/paired_fft_verify.py compare "$root" "$ref" > comparison.json
sha256sum -c --status inputs.sha256 parents.sha256
test -s comparison.json
sha256sum inputs.sha256 comparison.json > artifacts.sha256
echo FFT_COMPARISON_VERIFIED > COMPLETE
