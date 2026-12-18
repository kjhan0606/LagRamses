#!/bin/bash
#SBATCH --job-name=rar-ref-ic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_ic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/initial_conditions
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_reference_ic.sbatch")
pilot=$base/peak_parent_music_1772889
binary=$base/qumond_g434_zoom_ic_1762920/build/MUSIC
parent=/gpfs/kjhan/RAR_QUMOND/analysis/qumond_z99_initial_1758428
cmp "$pilot/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_parent_music_1772889/artifacts.sha256")
(cd "$pilot";grep -Fxq PAIRED_PARENT_FIELDS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
budget=4294967296
free=$(df -B1 --output=avail "$base" |tail -1)
test "$free" -gt $((2*budget))
root=$base/peak_reference_ic_$SLURM_JOB_ID
mkdir "$root"; cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
ln -s "$pilot" pilot
echo "Two z99 256^3 unigrid IC sets, seed 0, 100 Mpc/h. No snapshots or backups. Budget=$budget free=$free" > output_policy.txt
for name in peak_reference_ic peak_parent_music lcdm_g434_music_replay qumond_parent_spectra;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:provenance/results/peak_camb_power_1781005/result.json" > reference.json
git -C "$repo" show "$rev:provenance/results/peak_camb_power_1781005/binaries.sha256" > binaries.sha256
(cd "$parent";sha256sum --strict --status -c "$root/binaries.sha256")
mkdir -p {q,l}/work
cp pilot/{music_revision.txt,wnoise_0008.bin} .
for key in q l; do cp "pilot/$key/transfer_z99.dat" "$key/"; done
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python3
env -u LD_LIBRARY_PATH PYTHONPATH="$parent/source" "$py" -sB peak_reference_ic.py prepare
sha256sum *.py job.sbatch revision.txt music_revision.txt normalization.json reference.json binaries.sha256 output_policy.txt wnoise_0008.bin pilot/{inputs,artifacts}.sha256 {q,l}/{transfer_z99.dat,work/music.conf} "$binary" > inputs.sha256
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
env -u LD_LIBRARY_PATH "$py" -B peak_reference_ic.py compare > comparison.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb . |cut -f1)" -lt "$budget"
sha256sum inputs.sha256 summary.json comparison.json measures.txt {q,l}/{work/wnoise_0008.bin,work/music.conf_log.txt,music.log,ics/level_008/ic_*} > artifacts.sha256
echo PAIRED_REFERENCE_FIELDS_VERIFIED > COMPLETE
