#!/bin/bash
#SBATCH --job-name=rar-z9-gas-phase
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_phase_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_phase_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_phase.sbatch)
out=$base/analysis/peak_z9_phase_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/peak_z9_pair.sh >pair.sh
bash pair.sh "$repo" "$base"
for name in peak_parent_spectra peak_z9_phase g434_matched_density lcdm_g434_mode_pairs rar_zoom_source analyze_qumond_spherical_reference lcdm_g205_spatial_refinement_z49 ramses_snapshot_units; do
    show "tools/$name.py" >"$name.py"
done
show results/peak_linear_compare_1798822/modes.csv >reference.csv
show results/peak_linear_compare_1798822/gas.sha256 | grep 'ic_deltab$' >gas.sha256
test "$(wc -l <gas.sha256)" -eq 2
sha256sum --strict --status -c gas.sha256
sha256sum revision.txt job.sbatch *.py pair.sh reference.csv gas.sha256 {l,q}/{inputs.sha256,artifacts.sha256,logs.sha256} >inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun env -u PYTHONPATH -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_z9_phase.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 phase.csv >artifacts.sha256
echo Z9_GAS_PHASE_VERIFIED >COMPLETE
