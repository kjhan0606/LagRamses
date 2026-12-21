#!/bin/bash
#SBATCH --job-name=rar-evolved-gas-j
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_evolved_gas_spin_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_evolved_gas_spin_%j.err
set -Eeuo pipefail
umask 077
module purge
base=/gpfs/kjhan/RAR_QUMOND/analysis
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
kind=${2:?region}
case "$kind" in
control) sourceid=1802154 ;;
g434) sourceid=1803499 ;;
g451) sourceid=1802155 ;;
g470) sourceid=1802169 ;;
*) exit 2 ;;
esac
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show zoom_evolved_gas_spin.sbatch)
growth=$base/zoom_trace_growth_${kind}_$sourceid
out=$base/zoom_evolved_gas_spin_${kind}_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
(cd "$growth"; grep -Fxq "$kind TRACE_GROWTH_VERIFIED" COMPLETE; sha256sum --strict --status -c artifacts.sha256 selection.sha256 inputs.sha256)
for b in l q; do
    (cd "$growth/$b"; sha256sum --strict --status -c "$growth/$b-snapshot.sha256")
done
for script in zoom_evolved_gas_spin zoom_tag_spin lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density ramses_snapshot_units; do show "$script.py" >"$script.py"; done
sha256sum "$growth"/{selection.sha256,artifacts.sha256,l-snapshot.sha256,q-snapshot.sha256} >parents.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB zoom_evolved_gas_spin.py "$growth" >moments.json
sha256sum *.py job.sbatch revision.txt parents.sha256 moments.json >artifacts.sha256
echo ZOOM_EVOLVED_GAS_SPIN_VERIFIED >COMPLETE
