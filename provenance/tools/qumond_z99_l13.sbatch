#!/bin/bash
#SBATCH --job-name=rar-q-z99-l13
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_z99_l13_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_z99_l13_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full source revision}
case=${2:-fine_tighter}
[[ "$case" == fine_tighter || "$case" == coarse_fixed || "$case" == fine ]]
parent=$base/analysis/qumond_z99_initial_1758428
runner=provenance/tools/qumond_z99_l13.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
(cd "$parent"; grep -Fxq Z99_TRANSFER_DIAGNOSTIC_ONLY COMPLETE; sha256sum -c --status binaries.sha256 fine_tighter.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 268435456
root=$base/analysis/qumond_z99_l13_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$case" > case.txt
cp "$0" job.sbatch
for name in qumond_camb_thermo_probe qumond_l13_transfer_compare; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
printf 'Baryon-only GR z99 linear transfers to kmax approximately 1280 Mpc^-1, equivalent to L13 coverage. No GRAFIC or RAMSES snapshots. Free bytes=%s.\n' "$free" > output_policy.txt
cp "$parent/binaries.sha256" camb_binaries.sha256
export RAR_TC_HMIN=1e-9 RAR_INIT_HMIN=1e-9
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$parent/source"
py=/home/kjhan/miniconda3/bin/python3
env -u LD_LIBRARY_PATH "$py" -B -c 'import camb; print(camb.__file__)' | grep -Fx "$parent/source/camb/__init__.py" > import.log
srun --ntasks=1 --cpus-per-task=4 env -u LD_LIBRARY_PATH "$py" -B qumond_camb_thermo_probe.py --profile zoom99_l13 solve "$case" "$case" > transfer.log 2>&1
grep -q RAR_SWITCH transfer.log
if grep -Eq 'RAR_DVERK_V1|RAR_SPARSE_DONE' transfer.log; then exit 1; fi
test -s "$case/samples.npz"
srun --ntasks=1 --cpus-per-task=4 env -u LD_LIBRARY_PATH "$py" -B qumond_l13_transfer_compare.py "$parent/fine_tighter" "$case" > comparison.json
sha256sum revision.txt case.txt job.sbatch *.py output_policy.txt camb_binaries.sha256 import.log transfer.log "$case"/{samples.npz,settings.json} comparison.json > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo QUMOND_Z99_L13_TRANSFER_MEASURED > COMPLETE
