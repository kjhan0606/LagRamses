#!/bin/bash
#SBATCH --job-name=rar-q-peak-zoom-register
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_peak_zoom_registration_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_peak_zoom_registration_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full analysis revision}
old=$base/initial_conditions/qumond_g434_zoom_ic_1762920
verified=$base/initial_conditions/qumond_g434_zoom_ic_1763070
lcdm=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
peak=$repo/provenance/results/g434_parent_peak_registration_1766875/registration.json
runner=provenance/tools/qumond_peak_zoom_registration.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
(cd "$verified"; grep -Fxq GROUP434_Z99_BARYON_DIAGNOSTIC_IC_VERIFIED COMPLETE; sha256sum -c --status generation.sha256)
(cd "$old"; grep -E '  (build/MUSIC|transfer_z99.dat|normalization.json)$' inputs.sha256 | sha256sum -c --status)
(cd "$lcdm"; grep '  g434/wnoise_0008.bin$' reference_noise.sha256 | sha256sum -c --status)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
root=$base/initial_conditions/qumond_peak_zoom_registration_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
cp "$old/music_revision.txt" .
cp "$0" job.sbatch
ln -s "$old/transfer_z99.dat" transfer_z99.dat
for name in qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
printf '%s\n' 'Diagnostic independent QUMOND peak-centred L10 GRAFIC hierarchy. The archived L8 white noise is the explicit file seed, with a new compact refinement region and deterministic higher-level seeds. No lagRamses steps, snapshots or backups.' "Available bytes=$free, 4 GiB free-space gate." > output_policy.txt
py=/home/kjhan/miniconda3/bin/python
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PATH=/opt/ohpc/pub/intel/oneapi-2025.03/mpi/2021.17/bin:/home/kjhan/miniconda3/bin:$PATH
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:/home/kjhan/miniconda3/lib:${LD_LIBRARY_PATH:-}
srun --ntasks=1 --cpus-per-task=4 env -u LD_LIBRARY_PATH "$py" -B qumond_peak_zoom_registration.py prepare "$root" "$old" "$lcdm" --peak "$peak"
sha256sum revision.txt music_revision.txt job.sbatch *.py registration_input.json phase_anchor.bin transfer_z99.dat zoom/g434/music.conf > inputs.sha256
(cd zoom/g434; srun --mpi=pmi2 --ntasks=1 --cpus-per-task=4 "$old/build/MUSIC" music.conf > ../music.log 2>&1)
srun --ntasks=1 --cpus-per-task=4 env -u LD_LIBRARY_PATH "$py" -B qumond_peak_zoom_registration.py verify "$root" "$old" "$lcdm"
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 registration.json zoom/music.log zoom/g434/music.conf_log.txt zoom/g434/wnoise_*.bin zoom/ics/level_*/ic_* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo QUMOND_PEAK_ZOOM_REGISTRATION_MEASURED > COMPLETE
