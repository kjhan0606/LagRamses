#!/bin/bash
#SBATCH --job-name=rar-g973-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g973_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g973_pair_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/initial_conditions
src=$base/g973_tf9_1794390
ref=$base/peak_reference_ic_1781020
binary=$base/qumond_g434_zoom_ic_1762920/build/MUSIC
rev=$1
key=$2
[[ $rev =~ ^[0-9a-f]{40}$ && $key =~ ^[ql]$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g973_pair.sbatch")
root=$base/g973_pair_${key}_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
free=$(df -B1 --output=avail . |tail -1)
test "$free" -gt 34359738368
mkdir work
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "G973 $key common As, z99 L8-12 IC only. Estimate <=8 GiB including private noise copies, budget 16 GiB. No evolution, snapshots or backups. free_bytes=$free config=$root/work/music.conf" >policy.txt
git -C "$repo" show "$rev:provenance/tools/g973_pair.py" >g973_pair.py
for f in COMPLETE artifacts.sha256;do
    cmp "$src/$f" <(git -C "$repo" show "$rev:provenance/results/g973_tf9_1794390/$f")
done
(cd "$src";sha256sum --strict --status -c artifacts.sha256 metadata.sha256 inputs.sha256 fields.sha256)
for f in COMPLETE inputs.sha256 normalization.json music_revision.txt "$key/work/music.conf";do
    cmp "$ref/$f" <(git -C "$repo" show "$rev:provenance/results/peak_reference_ic_1781020/$f")
done
(cd "$ref";grep -E "  ($key/transfer_z99.dat|/gpfs/.*/build/MUSIC)$" inputs.sha256 > "$root/reference.sha256"
    test "$(wc -l < "$root/reference.sha256")" = 2
    sha256sum --strict --status -c "$root/reference.sha256")
cp "$ref"/{normalization.json,music_revision.txt} .
cp "$ref/$key/transfer_z99.dat" .
cp "$ref/$key/work/music.conf" reference.conf
cp "$src/g973/music.conf" geometry.conf
cp "$src"/g973/wnoise_*.bin work/
sed -n 's|  g973/wnoise_|  work/wnoise_|p' "$src/fields.sha256" >noise.sha256
test "$(wc -l < noise.sha256)" = 4
sha256sum --strict --status -c noise.sha256
py=/home/kjhan/miniconda3/bin/python3
env -u LD_LIBRARY_PATH "$py" -IsB g973_pair.py prepare "$key"
sha256sum job.sbatch revision.txt policy.txt g973_pair.py *.conf work/music.conf music_revision.txt normalization.json transfer_z99.dat "$binary" noise.sha256 reference.sha256 "$src/artifacts.sha256" "$ref/inputs.sha256" >inputs.sha256
export PATH=/opt/ohpc/pub/intel/oneapi-2025.03/mpi/2021.17/bin:/home/kjhan/miniconda3/bin:$PATH
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:/home/kjhan/miniconda3/lib:${LD_LIBRARY_PATH:-}
(cd work; srun --mpi=pmi2 --cpu-bind=cores "$binary" music.conf >../music.log 2>&1)
grep -Fq 'Will use levelmin = 9 to compute density field' music.log
grep -Fq 'Input transfer table covers the nonzero Fourier modes' work/music.conf_log.txt
grep -Fq 'Done!' music.log
if grep -Eiq 'ERROR:|FATAL|failed to converge|invalid conversion|(^|[^[:alpha:]])nan([^[:alpha:]]|$)' music.log;then exit 1;fi
env -u LD_LIBRARY_PATH "$py" -IsB g973_pair.py verify "$key" >check.json
sha256sum --strict --status -c noise.sha256 inputs.sha256
stat -c '%s %n' ics/level_*/ic_* work/wnoise_*.bin >sizes.txt
awk '{s+=$1} END{exit !(s>0 && s<17179869184)}' sizes.txt
cp work/music.conf effective.conf
sha256sum music.log work/music.conf_log.txt >logs.sha256
sha256sum ics/level_*/ic_* >fields.sha256
sha256sum revision.txt effective.conf inputs.sha256 noise.sha256 check.json policy.txt sizes.txt logs.sha256 fields.sha256 >artifacts.sha256
echo G973_PAIRED_IC_GENERATED_ONLY >COMPLETE
