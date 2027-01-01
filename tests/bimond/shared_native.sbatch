#!/bin/bash
#SBATCH --job-name=rar-bimond-native-mode
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --dependency=afterok:1920051
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_native_mode_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_native_mode_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load gnu13
base=/gpfs/kjhan/RAR_QUMOND
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
camb=$project/code/lagCAMB
rev=$1
lag=8e56d4aeeb3d81ea3cdcc10e115ed8f3f8c1f23e
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
cmp "$0" <(git -C "$repo" show "$rev:tests/bimond/shared_native.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 16*1024*1024 ))
out=$base/analysis/bimond_native_mode_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
printf '%s\n' "$rev" "$lag" >revisions.txt
echo "Linear mode verification in memory. Zero snapshots and backups. Free bytes $free." >policy.txt
cp "$0" job.sbatch
for f in chart_cells.py test_shared_native.py verify_shared_native.py; do
    git -C "$repo" show "$rev:tests/bimond/$f" >"$f"
done
for f in bimond_chart_fields.f90 bimond_shared.f90; do
    git -C "$repo" show "$rev:patch/lagRamses/$f" >"$f"
done
git -C "$camb" show "$lag:camb/bimond_shared_dust.py" >bimond_shared_dust.py
prior=$base/analysis/bimond_shared_dust_1920051
(
    cd "$prior"
    test ! -e FAILED
    grep -Fxq BIMOND_SHARED_DUST_VERIFIED COMPLETE
    grep -Fxq 2fa2536c30e905bce6de5e822b4bac9dd422d30d revision.txt
    sha256sum --strict --status -c artifacts.sha256 source.sha256
    cmp camb/bimond_shared_dust.py "$out/bimond_shared_dust.py" -n "$(stat -c %s camb/bimond_shared_dust.py)"
)
sha256sum "$prior"/{COMPLETE,artifacts.sha256,constraint.json} >parents.sha256
gfortran --version >compiler.txt
gfortran -std=f2008 -Wall -Wextra -Werror -O2 -fcheck=all -fPIC -c bimond_shared.f90
gfortran -std=f2008 -O2 -fcheck=all -shared -fPIC bimond_shared.o bimond_chart_fields.f90 -o shared.so
sha256sum parents.sha256 job.sbatch revisions.txt policy.txt compiler.txt *.f90 *.py shared.so >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BIMOND_SHARED_LIB=$out/shared.so
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB test_shared_native.py -v >tests.txt 2>&1
srun --ntasks=1 --cpus-per-task=1 "$py" -IsB verify_shared_native.py >comparison.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 tests.txt comparison.json >artifacts.sha256
echo BIMOND_NATIVE_MODE_VERIFIED >COMPLETE
