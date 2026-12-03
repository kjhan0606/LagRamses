#!/bin/bash
#SBATCH --job-name=rar-dwarf-parent-ic
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_parent_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_parent_ic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/initial_conditions/dmo_parent_z49_n256_1269226
music=/home/kjhan/BackUP/rar/build/lagmusic_qumond_cpu_20261103/MUSIC
revision=${1:?Pass the full RAR source commit}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/rar_dwarf_parent_ic.sbatch")
test -f "$parent/COMPLETE"
printf '%s  %s\n' 0ef2082836a15fd890f6c3893cfb9780402eb3a7eebc6c45447703bd889b8494 "$parent/artifacts.sha256" | sha256sum -c --status
(cd "$parent" && sha256sum -c --status artifacts.sha256)
printf '%s  %s\n' 687220cdb68d6ee9fafd4da3a23b1ef751dcb10d3ce621a183ee1fd66f9fe415 "$music" | sha256sum -c --status
available=$(df -B1 "$base" | awk 'END {print $4}')
budget=$((12*1024**3))
test "$available" -ge "$((budget+8*1024**3))"
root=$base/initial_conditions/dmo_parent_z49_n512_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
mkdir "$root/work" "$root/revision"
cp "$0" "$root/job.sbatch"
printf '%s\n' "$revision" > "$root/revision.txt"
sha256sum "$music" > "$root/music.sha256"
dense=provenance/results/lcdm_photometric_l12_inputs_1578517/200/transfer_z49.dat
git -C "$repo" archive "$revision" provenance/tools/rar_dwarf_parent_ic.py \
    provenance/tools/lcdm_g434_music_replay.py "$dense" | tar -x -C "$root/revision"
python=/home/kjhan/miniconda3/bin/python
script=$root/revision/provenance/tools/rar_dwarf_parent_ic.py
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
env -u LD_LIBRARY_PATH "$python" -B "$script" stage "$root" "$root/revision/$dense"
printf 'purpose=uniform z49 512^3 one-fluid ICs for dwarf halo selection\nsnapshots=0\nbackups=0\nexpected_fields=7\nexpected_white_noise_files=1\nbudget_bytes=%s\nfree_bytes_before=%s\neffective_config=%s\n' \
    "$budget" "$available" "$root/effective.conf" > "$root/output_policy.txt"
cat "$root/output_policy.txt" "$root/inputs.json"
(cd "$root/work" && srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores "$music" "$root/effective.conf" > "$root/music.log" 2>&1)
for marker in 'seed 20261103' 'constrained random number set with seed 20261104' \
    'using coarse mode replacement' 'Invoking unigrid FFT Poisson solver' 'Done!'; do
    grep -Fq "$marker" "$root/music.log"
done
if grep -Eiq 'ERROR:|FATAL|invalid conversion|(^|[^[:alpha:]])nan([^[:alpha:]]|$)' "$root/music.log"; then
    touch "$root/FAILED"
    exit 1
fi
env -u LD_LIBRARY_PATH "$python" -B "$script" verify "$root" --workers "$SLURM_CPUS_PER_TASK"
cd "$root"
test "$(du --apparent-size -s -B1 . | cut -f1)" -le "$budget"
sha256sum effective.conf transfer.dat inputs.json output_policy.txt revision.txt job.sbatch music.sha256 music.log \
    effective.conf_log.txt work/wnoise_0009.bin ics/level_009/ic_* realized_modes.json > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'DWARF_PARENT_IC_VERIFIED\n' > COMPLETE
