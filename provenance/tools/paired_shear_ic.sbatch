#!/bin/bash
#SBATCH --job-name=rar-shear-ic
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_shear_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_shear_ic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_shear_ic.sbatch")
root=$base/runs/paired_shear_${SLURM_JOB_ID:?}
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 805306368
mkdir "$root"
cd "$root"
trap 'touch STAGING_FAILED' ERR
cp "$0" stage.sbatch
echo "$rev" > revision.txt
cat > policy.txt <<'NOTE'
Short analytic advection test with cosmological expansion. Start z=49. No self-gravity, cooling, stellar sources, metals, dust, sinks, AGN or RT. Fixed levels 4/5 or 5/6. Matched 28 steps. No snapshots or backups. The dummy noutput=1 at aout=1.1 (z=-0.09091) and tout=1e100 is unreachable. foutput=fbackup=1e9 with step-zero guard. Zero bytes in dumps. Reserve 768 MiB for inputs, executables and diagnostics.
NOTE
git -C "$repo" archive "$rev" -- provenance/tools/{paired_shear_ic,paired_parent_ic,paired_parent_cic,lcdm_parent_source,qumond_parent_spectra,lcdm_g434_music_replay,qumond_noise_replay}.py \
    provenance/results/{paired_mesh_1758466,paired_sonic_1758319}/simulation/baseline/run/effective.nml |tar xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -Bs provenance/tools/paired_shear_ic.py provenance/results > paths.txt
test "$(wc -l < paths.txt)" = 24
sha256sum fields/*/*/ic*/ic_* > fields.sha256
test "$(wc -l < fields.sha256)" = 60
sha256sum stage.sbatch revision.txt policy.txt cases.txt paths.txt fields.json fields.sha256 provenance/tools/*.py */run/effective.nml > stage.sha256
sha256sum --status -c stage.sha256 fields.sha256
echo SHEAR_INPUTS_ONLY > STAGED
