#!/bin/bash
#SBATCH --job-name=rar-gr-ic-primordial
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_gr_ic_primordial_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_gr_ic_primordial_%j.err
set -Eeuo pipefail
umask 077

project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
archive=$base/initial_conditions/qumond_lcdm_grafic_z49_n256_1260246
root=$base/initial_conditions/qumond_lcdm_common_as_${SLURM_JOB_ID:?}
music=$project/build/lagmusic_qumond_cpu_20261103/MUSIC
python=/home/kjhan/miniconda3/bin/python3
tool=provenance/tools/qumond_primordial_ic_replay
norm=provenance/results/qumond_gr_transfer_sampling_1272228/primordial_normalization.json
revision=${1:?Pass the committed full RAR Git revision}

test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
cmp -s "$0" <(git -C "$repo" show "$revision:$tool.sbatch")
grep -Fxq GRAFIC_N256_CONDITIONAL_PAIR_COMPLETE "$archive/COMPLETE"
printf '%s  %s\n' 687220cdb68d6ee9fafd4da3a23b1ef751dcb10d3ce621a183ee1fd66f9fe415 "$music" | sha256sum -c --status
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -ge "$((4*1024**3))"
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf '%s\n' "$revision" > revision.txt
printf 'purpose=common-As GR transfer replay at z=49, 256 cubed\nRAMSES_snapshots=0\nGRAFIC_outputs=20 (about 1.35 GB)\nreserved_bytes=%s\nfree_bytes_before=%s\n' \
    "$((4*1024**3))" "$free" > output_policy.txt
grep -E '/(ics_(qumond|lcdm)/level_008/ic_|(qumond|lcdm)_n256\.conf$|(lcdm_control|qumond_baryon)_transfer_out_z49\.dat$|work_(qumond|lcdm)/wnoise_0008\.bin$)' \
    "$archive/artifacts.sha256" > archival_inputs.sha256
test "$(wc -l < archival_inputs.sha256)" -eq 26
sha256sum -c --status archival_inputs.sha256
git -C "$repo" show "$revision:$tool.py" > replay.py
git -C "$repo" show "$revision:provenance/tools/lcdm_g434_music_replay.py" > lcdm_g434_music_replay.py
git -C "$repo" show "$revision:$norm" > normalization.json
for branch in qumond lcdm; do
    mkdir "work_$branch"
    cp "$archive/work_$branch/wnoise_0008.bin" "work_$branch/"
done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
srun --ntasks=1 "$python" -B replay.py stage "$archive" "$root" normalization.json
for branch in qumond lcdm; do
    (
        cd "work_$branch"
        srun --mpi=pmi2 --ntasks=1 "$music" "$root/$branch.conf" > "$root/$branch.log" 2>&1
    )
    cmp -s "$archive/work_$branch/wnoise_0008.bin" "work_$branch/wnoise_0008.bin"
    test "$(find "ics_$branch/level_008" -maxdepth 1 -type f -name 'ic_*' | wc -l)" -eq 10
    if grep -Eiq 'ERROR:|FATAL|invalid conversion' "$branch.log"; then exit 1; fi
done
cmp -s work_qumond/wnoise_0008.bin work_lcdm/wnoise_0008.bin
srun --ntasks=1 "$python" -B replay.py check "$archive" "$root" normalization.json
sha256sum -c --status archival_inputs.sha256
sha256sum "$music" revision.txt output_policy.txt archival_inputs.sha256 replay.py lcdm_g434_music_replay.py \
    normalization.json {qumond,lcdm}.{conf,log} work_{qumond,lcdm}/wnoise_0008.bin \
    ics_{qumond,lcdm}/level_008/ic_* field_rescaling.json > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'COMMON_AS_GR_IC_COMPLETE\n' > COMPLETE
