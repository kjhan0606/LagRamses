#!/bin/bash
#SBATCH --job-name=g1059-phase
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g1059_phase_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g1059_phase_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g1059_phase.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/g1059_phase_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Read-only parent particle tracing. No measured speed values, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
ic=$base/../initial_conditions
mkdir products
cat > parents.sha256 <<END
a15a81df64e8095399851cc8ce48a0c20434534da920d51f23416e13128c7bbf  $ic/qumond_lcdm_grafic_z49_n256_1260246/work_lcdm/wnoise_0008.bin
635f282b3d1629c892b89df710dec73353b35689c66b4453a61214586fd08d94  $ic/dmo_parent_z49_n512_1754998/work/wnoise_0009.bin
END
git -C "$repo" show "$rev:provenance/results/ddo47_buffer_1756732/products/points_4.txt" > points.txt
for name in lcdm_g1059_ic_1756774 lcdm_g1059_l11_1756821; do
    src=$ic/$name/g1059
    sed -n '/Grid structure for density convolution:/,/Computing white noise/p' "$src/music.conf_log.txt" > "$name.txt"
    sha256sum "$src"/wnoise_000{8,9}.bin >> parents.sha256
done
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/g1059_phase.py "$ic" products > products/geometry.txt
sha256sum -c --status parents.sha256
cp points.txt lcdm_g1059*.txt products/
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo G1059_PHASE_COMPLETE > COMPLETE
