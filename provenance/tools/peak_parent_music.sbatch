#!/bin/bash
#SBATCH --job-name=rar-parent-music
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_music_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_music_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/initial_conditions
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_music.sbatch")
q=$base/qumond_peak_l13_ic_1768731
l=$base/lcdm_peak_l13_ic_1772684
binary=$base/qumond_g434_zoom_ic_1762920/build/MUSIC
printf '%s  %s\n' 841e891a916df55b1bec52d1ac3789f7384288bb23987185d7a665089052819f "$binary" \
 a3a20d47cafd1f98e5878295badcd3283587036a168d012209cd8af7d3f0d1e4 "$l/zoom/g434/music.conf" | sha256sum --strict --status -c -
(cd "$q"; grep -E '  (normalization.json|transfer_z99.dat|zoom/g434/music.conf)$' inputs.sha256 | sha256sum --strict --status -c -)
(cd "$l"; grep '  transfer_z99.dat$' artifacts.sha256 | sha256sum --strict --status -c -)
budget=4294967296
free=$(df -B1 --output=avail "$base" |tail -1)
test "$free" -gt $((2*budget))
root=$base/peak_parent_music_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo "Two z99 unigrid IC sets, seed 0, 100 Mpc/h, no snapshots or backups. Budget=$budget free=$free" > output_policy.txt
for name in peak_parent_music lcdm_g434_music_replay qumond_parent_spectra; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
mkdir -p {q,l}/work
cp "$q"/{normalization.json,music_revision.txt} .
for key in q l; do
    cp "${!key}/zoom/g434/music.conf" "$key/donor.conf"
    cp "${!key}/transfer_z99.dat" "$key/"
done
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python3
"$py" -B peak_parent_music.py prepare
sha256sum *.py job.sbatch revision.txt music_revision.txt normalization.json output_policy.txt wnoise_0008.bin {q,l}/{donor.conf,transfer_z99.dat,work/music.conf} "$binary" > inputs.sha256
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PATH=/opt/ohpc/pub/intel/oneapi-2025.03/mpi/2021.17/bin:/home/kjhan/miniconda3/bin:$PATH
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:/home/kjhan/miniconda3/lib:${LD_LIBRARY_PATH:-}
for key in q l; do
    cp wnoise_0008.bin "$key/work/"
    (cd "$key/work"; srun --mpi=pmi2 "$binary" music.conf > ../music.log 2>&1)
    cmp wnoise_0008.bin "$key/work/wnoise_0008.bin"
    grep -Fq 'Input transfer table covers the nonzero Fourier modes' "$key/work/music.conf_log.txt"
    grep -Fq "Done!" "$key/music.log"
done
env -u LD_LIBRARY_PATH "$py" -B peak_parent_music.py verify > summary.json 2> measures.txt
sha256sum --strict --status -c inputs.sha256
test "$(du -sb . |cut -f1)" -lt "$budget"
sha256sum inputs.sha256 summary.json measures.txt {q,l}/{work/wnoise_0008.bin,work/music.conf_log.txt,music.log,ics/level_008/ic_*} > artifacts.sha256
echo PAIRED_PARENT_FIELDS_VERIFIED > COMPLETE
