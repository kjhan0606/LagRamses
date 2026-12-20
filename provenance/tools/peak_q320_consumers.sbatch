#!/bin/bash
#SBATCH --job-name=peak-q320-consumers
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_q320_consumers_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_q320_consumers_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_q320_consumers.sbatch)
out=$base/peak_q320_consumers_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Synthetic directory selection only. No simulation or snapshot.' >policy.txt
for name in peak_q320_consumers peak_q320_route peak_density_growth peak_seed_force_audit peak_gas_impulse ramses_snapshot_units lcdm_g205_spatial_refinement_z49 peak_contrast_terms peak_mass_history peak_compression_mass peak_shell_contraction peak_zoom_dirichlet;do
    show "tools/$name.py" >"$name.py"
done
for file in peak_q320_stage.sh peak_compression_mass.sbatch peak_path_check.sbatch peak_contrast_terms.sbatch;do
    show "tools/$file" >"$file"
    bash -n "$file"
done
cmp <(git -C "$repo" show 3021b8df7b53b45bb02b2e9bc5ee5dc297cf5063:provenance/tools/peak_compression_mass.py) \
    <(sed -e '/^    from peak_density_growth import snapshot_number$/d' \
        -e '/^    num = snapshot_number(site, m, step, num)$/d' peak_compression_mass.py)
sha256sum *.py *.sbatch *.sh revision.txt policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB peak_q320_consumers.py >tests.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 policy.txt tests.json >artifacts.sha256
echo CONSUMER_SELECTION_VERIFIED >COMPLETE
