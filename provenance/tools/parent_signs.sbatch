#!/bin/bash
#SBATCH --job-name=rar-signed-z49
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/parent_signs_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/parent_signs_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/parent_signs.sbatch")
d=$base/analysis/parent_signs_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read-only z49 transfer and signed power comparison. No GRAFIC or RAMSES outputs." > policy.txt
for name in parent_signs qumond_parent_spectra qumond_noise_replay lcdm_g434_music_replay;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
for file in spectra.json archive.sha256;do
    git -C "$repo" show "$rev:provenance/results/qumond_parent_spectra_1749701/$file" > "$file"
done
git -C "$repo" show "$rev:provenance/results/qumond_parent_spectra_1757442/normalization.json" > normalization.json
cat > data.sha256 <<EOF
c25df420b021386d2011cb694891ee64e04e41dc10b9e1fe32f3a18b286b8a68  spectra.json
fa5807c0b63de7fe7fa7046fa3c3993d626c20023d46e7fd2b5f79a4bfacf655  archive.sha256
d4f6f048a782ba3de46f19f57cc02449c9c9aef43ac6905fd5401f6bc48d663d  $base/analysis/q_camb_full_l10_k51200_1271319/dense_transfer.dat
5164770087306c4952b44305efd62d0b90cd4f76985c476eeec866dfd3ddc5b1  $base/analysis/q_camb_full_l10_k102400_1272226/dense_transfer.dat
b5bda9b187ce0acb8ea55991d6b7aa2ae43b876d8a6d45e4126ee28449d06895  $base/analysis/parent_resume_1758827/artifacts.sha256
42a0c6177c8c073568235f6a06cd5b167672b89132d69d3922f69d5536436a90  $base/analysis/q_camb_thermo_1757359/artifacts.sha256
EOF
check() {
    sha256sum --quiet -c data.sha256 archive.sha256
    (cd "$base/analysis/parent_resume_1758827";sha256sum --quiet -c artifacts.sha256 baseline.sha256 inputs.sha256 boost_2.sha256 boost_4.sha256)
    (cd "$base/analysis/q_camb_thermo_1757359";sha256sum --quiet -c artifacts.sha256)
}
check
sha256sum job.sbatch revision.txt policy.txt *.py *.json data.sha256 archive.sha256 > inputs.sha256
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONNOUSERSITE=1
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
srun --ntasks=1 "$py" -EB parent_signs.py "$base" > review.log
mkdir repeat
(cd repeat;cp ../{radial.npz,spectra.json,normalization.json} .; "$py" -EB ../parent_signs.py)
for name in shifts correlations replay;do cmp "$name.csv" "repeat/$name.csv";done
check
sha256sum --quiet -c inputs.sha256
sha256sum inputs.sha256 radial.npz *.csv review.log > artifacts.sha256
echo SIGNED_PARENT_COMPARISON > COMPLETE
