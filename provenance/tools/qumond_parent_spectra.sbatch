#!/bin/bash
#SBATCH --job-name=rar-parent-spectra
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_parent_spectra_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_parent_spectra_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
archive=$base/initial_conditions/qumond_lcdm_grafic_z49_n256_1260246
root=$base/analysis/qumond_parent_spectra_${SLURM_JOB_ID:?}
revision=${1:?full revision}
[[ $# == 1 || ( $# == 2 && ( $2 == --paired-ic || $2 == --paired-reader ) ) ]]
mode=${2:-spectra}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_parent_spectra.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
reserve=67108864
if [[ $mode == --paired-reader ]]; then
    test "${SLURM_MEM_PER_NODE:-0}" -ge 32768
    reserve=4294967296
fi
test "$free" -gt "$reserve"
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
cp "$0" job.sbatch
grep -Fxq GRAFIC_N256_CONDITIONAL_PAIR_COMPLETE "$archive/COMPLETE"
grep -E '/(ics_(qumond|lcdm)/level_008/ic_(deltab|velb[xyz])|(lcdm_control|qumond_baryon)_transfer_out_z49.dat|work_(qumond|lcdm)/wnoise_0008.bin)$' "$archive/artifacts.sha256" > archive.sha256
test "$(wc -l < archive.sha256)" -eq 12
sha256sum --quiet -c archive.sha256
cmp "$archive/work_qumond/wnoise_0008.bin" "$archive/work_lcdm/wnoise_0008.bin"
cmp archive.sha256 <(git -C "$repo" show "$revision:provenance/results/qumond_parent_spectra_1749701/archive.sha256")
git -C "$repo" show "$revision:provenance/results/qumond_gr_transfer_sampling_1272228/lcdm_cdm.sha256" > cdm.sha256
cmp cdm.sha256 <(grep -E '/ics_lcdm/level_008/ic_(posc|velc)[xyz]$' "$archive/artifacts.sha256")
sha256sum --quiet -c cdm.sha256
for name in paired_parent_cic paired_parent_ic lcdm_parent_source qumond_parent_spectra lcdm_g434_music_replay qumond_noise_replay; do
    git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$revision:provenance/results/qumond_gr_transfer_sampling_1272228/primordial_normalization.json" > normalization.json
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B qumond_parent_spectra.py "$archive"
sha256sum --quiet -c archive.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B qumond_noise_replay.py "$archive"
sha256sum --quiet -c archive.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B lcdm_parent_source.py "$archive"
sha256sum --quiet -c cdm.sha256 archive.sha256
extra=()
if [[ "$mode" != spectra ]]; then
    printf '%s\n' 'purpose=restricted z49 GR inputs and optional standalone reader. No evolution, snapshots or backups.' \
        'expected_GRAFIC_files=32 bytes=2367232' "reserved_bytes=$reserve" "mode=$mode" "free_bytes_before=$free" > output_policy.txt
    srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B paired_parent_ic.py "$archive"
    fields=(paired/{lcdm,qumond}/ic{4,5}/ic_*)
    test "${#fields[@]}" -eq 32
    sha256sum --quiet -c cdm.sha256 archive.sha256
    extra=(output_policy.txt paired.json "${fields[@]}")
    if [[ "$mode" == --paired-reader ]]; then
        sha256sum "${extra[@]}" > paired_inputs.sha256
        git -C "$repo" show "$revision:provenance/tools/paired_reader_build.sh" > reader.sh
        source ./reader.sh
    fi
fi
sha256sum "${extra[@]}" linear_source.json cdm.sha256 noise_replay.json revision.txt job.sbatch archive.sha256 normalization.json *.py spectra.json > artifacts.sha256
sha256sum --quiet -c artifacts.sha256
if [[ $mode == --paired-reader ]]; then
    sha256sum --quiet -c paired_inputs.sha256 reader.sha256
    printf 'PAIRED_READER_VERIFIED\n' > READER_COMPLETE
fi
printf 'PARENT_SPECTRA_COMPLETE\n' > COMPLETE
