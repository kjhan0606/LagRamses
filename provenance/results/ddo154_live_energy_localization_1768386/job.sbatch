#!/bin/bash
#SBATCH --job-name=rar-ddo154-energy-localization
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_live_energy_localization_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_live_energy_localization_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned analysis revision}
parent=$base/runs/ddo154_live_disc_response_1767114_1
runner=provenance/tools/ddo154_live_energy_localization.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
(cd "$parent"; test -e FAILED; grep -Fq 'Run completed' run.log; sha256sum --strict --status -c inputs.sha256; test -f output_00001/COMPLETE)
root=$base/analysis/ddo154_live_energy_localization_${SLURM_JOB_ID:?}
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 268435456
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/ddo154_live_energy_localization.py" > audit.py
printf '%s\n' "Read-only chunked localization of the original failed QUMOND snapshot. No repair, rerun, new snapshot or backup. Free bytes=$free; budget 256 MiB." > output_policy.txt
sha256sum job.sbatch revision.txt audit.py output_policy.txt "$parent/inputs.sha256" "$parent/output_00001/data_00001.h5" "$parent/run.log" "$parent/seed.json" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 --cpus-per-task=2 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B audit.py "$parent/output_00001/data_00001.h5" "$parent/run.log" "$parent/seed.json" > localization.json
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 localization.json > artifacts.sha256
echo DDO154_LIVE_ENERGY_FAILURE_LOCALIZED > COMPLETE
