#!/bin/bash
#SBATCH --job-name=rar-dwarf-modes
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g973_modes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g973_modes_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ref=$base/initial_conditions/lcdm_g973_l12_1757119
new=$base/initial_conditions/g973_tf9_1794390
rev=$1
mode=modes
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g973_modes.sbatch)
d=$base/analysis/g973_modes_${SLURM_JOB_ID:?}
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read-only $mode comparison of MUSIC ICs. No evolution or snapshots. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in g973_modes g973_phase lcdm_g434_trace_density lcdm_g434_displaced; do show "$name.py" >"$name.py";done
for f in inputs.sha256 parents.sha256 artifacts.sha256 COMPLETE; do
    cmp "$ref/$f" <(git -C "$repo" show "$rev:provenance/results/g973_ic_1757119/$f")
done
(cd "$ref"; sha256sum --strict --status -c inputs.sha256 parents.sha256 artifacts.sha256)
sha256sum *.py "$ref"/{inputs.sha256,parents.sha256,artifacts.sha256} >inputs.sha256
cmp "$new/job.sbatch" <(show g973_tf9.sbatch)
grep -Fxq 239b9b4e326411f58564847ff5d1f7097bc8d7d1 "$new/revision.txt"
grep -q 'Loading white noise from file .*wnoise_0012.bin' "$new/g973/music.conf_log.txt"
grep -Fxq G973_VALIDATED_phase "$base/analysis/g973_phase_1794395/COMPLETE"
(cd "$base/analysis/g973_phase_1794395";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
sed -n '/Grid structure for density convolution:/,/Computing white noise/p' "$new/g973/music.conf_log.txt" >grid.txt
sha256sum "$new"/{job.sbatch,revision.txt,g973/music.conf,g973/wnoise_*.bin} grid.txt >>inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB g973_modes.py
sha256sum --strict --status -c inputs.sha256
sha256sum *.py modes.json job.sbatch policy.txt grid.txt revision.txt inputs.sha256 >artifacts.sha256
echo G973_NOISE_BANDS_VERIFIED >COMPLETE
