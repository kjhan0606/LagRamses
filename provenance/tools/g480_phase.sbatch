#!/bin/bash
#SBATCH --job-name=rar-g480-phase
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_phase_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_phase_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_phase.sbatch")
low=$base/initial_conditions/dmo_g480_l11_1758457
nine=$base/initial_conditions/dmo_parent_z49_n512_1754998/work/wnoise_0009.bin
grep -Fxq 48276dacd9802f940cf23820d8374e88439b2c6f "$low/revision.txt"
test -s "$low/work/wnoise_0011.bin"
root=$base/analysis/g480_phase_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
echo "$rev" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
(cd "$low"; sha256sum -c --status inputs.sha256)
echo "635f282b3d1629c892b89df710dec73353b35689c66b4453a61214586fd08d94  $nine" > parents.sha256
sha256sum "$low"/{forecast.json,points.txt,work/wnoise_*.bin} >> parents.sha256
grep -A9 'Grid structure for density convolution:' "$low/work/music.conf_log.txt" > grid.log
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/g480_phase.py "$low" "$nine" phase.json
sha256sum -c --status parents.sha256
grep -A9 'Grid structure for density convolution:' "$low/work/music.conf_log.txt" | cmp - grid.log
sha256sum revision.txt job.sbatch parents.sha256 grid.log phase.json > artifacts.sha256
echo G480_PHASE_ONLY > COMPLETE
