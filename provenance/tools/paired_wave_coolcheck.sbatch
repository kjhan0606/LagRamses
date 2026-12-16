#!/bin/bash
#SBATCH --job-name=rar-wave-cooling-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_wave_coolcheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_wave_coolcheck_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
job=$2
source_rev=$3
[[ "$job" =~ ^[0-9]+$ && "$source_rev" =~ ^[0-9a-f]{40}$ ]]
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_wave_coolcheck.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 268435456
out=$base/analysis/paired_wave_coolcheck_$SLURM_JOB_ID
archive=provenance/results/paired_stream_fine_1762232/fields/fields.npz
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/paired_wave_coolcheck.py" > paired_wave_coolcheck.py
git -C "$repo" show "b6169ca099beeac07062828faab2c109bafe686f:$archive" > reference.npz
cmp reference.npz "$base/analysis/paired_stream_phase_1762264/fields.npz"
for i in 0 1 2 3;do
    p=$base/runs/paired_wave_cooling_"$job"_"$i"
    (cd "$p"
     grep -Fxq "$source_rev" revision.txt
     grep -Fxq RAR_COOLING_PAIR_VERIFIED COMPLETE
     sha256sum --status -c inputs.sha256 parents.sha256 gate/artifacts.sha256 full/artifacts.sha256)
    read -r gas dt < "$p/case.txt"
    [[ $gas == qumond || $gas == newtonian ]]
    [[ $dt == 0.02 || $dt == 0.01 ]]
    key=cool${dt#0}_$gas
    test ! -e "$key.npz"
    cp "$p/full/density.npz" "$key.npz"
    cp "$p/full/audit.json" "$key.json"
    sha256sum "$p"/{inputs,parents}.sha256 "$p/full/artifacts.sha256" >> parents.sha256
done
sha256sum *.{json,npz,py} job.sbatch revision.txt parents.sha256 > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH PYTHONOPTIMIZE
/home/kjhan/miniconda3/bin/python -IB paired_wave_coolcheck.py |tee report.txt
sha256sum --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 report.txt response.csv fields.npz > artifacts.sha256
echo RAR_COOLING_RESPONSE_MEASURED > COMPLETE
