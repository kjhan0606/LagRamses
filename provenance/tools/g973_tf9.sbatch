#!/bin/bash
#SBATCH --job-name=rar-g973-tf9
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g973_tf9_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g973_tf9_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/initial_conditions
ref=$base/lcdm_g973_l12_1757119
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g973_tf9.sbatch")
root=$base/g973_tf9_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
free=$(df -B1 --output=avail . |tail -1)
test "$free" -gt 34359738368
mkdir g973 200
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "z=99 two-fluid pilot. L9 full periodic density grid, L8-12 GRAFIC. No evolution, dumps or backups. Estimate 8 GiB, budget 16 GiB. free_bytes=$free config=$root/g973/music.conf" >policy.txt
for f in inputs.sha256 parents.sha256 artifacts.sha256 COMPLETE; do
    cmp "$ref/$f" <(git -C "$repo" show "$rev:provenance/results/g973_ic_1757119/$f")
done
(cd "$ref"; sha256sum --strict --status -c inputs.sha256 parents.sha256)
sha256sum "$ref"/{inputs.sha256,parents.sha256,artifacts.sha256,g973/music.conf} >parents.sha256
cp "$ref/MUSIC" .
cp "$ref/200/transfer_z99.dat" 200/
test "$(grep -c '^levelmin_TF = 8$' "$ref/g973/music.conf")" = 1
sed 's/^levelmin_TF = 8$/levelmin_TF = 9/' "$ref/g973/music.conf" >g973/music.conf
for key in 'levelmin = 8' 'levelmin_TF = 9' 'levelmax = 12' 'zstart = 99' 'baryons = yes' 'periodic_TF = yes' \
           'kspace_TF = yes' 'seed[8] = 20261103' 'seed[9] = 20261104' 'filename = ../ics'; do
    grep -Fxq "$key" g973/music.conf
done
sha256sum MUSIC 200/transfer_z99.dat g973/music.conf >inputs.sha256
(cd g973; srun --mpi=pmi2 --cpu-bind=cores "$root/MUSIC" music.conf >"$root/music.log" 2>&1)
grep -Fq 'Will use levelmin = 9 to compute density field' music.log
grep -Fq 'Done!' music.log
if grep -Eiq 'ERROR:|FATAL|invalid conversion|(^|[^[:alpha:]])nan([^[:alpha:]]|$)' music.log;then exit 1;fi
test "$(stat -c %s g973/wnoise_0009.bin)" = 1073741836
for level in 008 009 010 011 012;do
    for field in deltab posc{x,y,z} velb{x,y,z} velc{x,y,z} refmap pvar_00001;do
        test -s "ics/level_$level/ic_$field"
    done
    cmp "ics/level_$level/ic_refmap" "$ref/ics/level_$level/ic_refmap"
done
stat -c '%s %n' ics/level_*/ic_* g973/wnoise_*.bin >sizes.txt
awk '{s+=$1} END{exit !(s>0 && s<17179869184)}' sizes.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum revision.txt job.sbatch policy.txt sizes.txt inputs.sha256 parents.sha256 music.log g973/music.conf_log.txt >metadata.sha256
sha256sum ics/level_*/ic_* g973/wnoise_*.bin >fields.sha256
sha256sum metadata.sha256 fields.sha256 >artifacts.sha256
echo G973_TF9_GENERATED_ONLY >COMPLETE
