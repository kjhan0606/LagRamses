#!/bin/bash
#SBATCH --job-name=rar-g451-tides
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=9G
#SBATCH --time=00:20:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_tides_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_tides_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_tides.sbatch)
parent=$base/analysis/g451_env_1894990
cmp "$parent/artifacts.sha256" <(show results/g451_env_1894990/artifacts.sha256)
(cd "$parent"
 test ! -e FAILED
 grep -Fxq G451_ENV_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 sources.sha256)
out=$base/analysis/g451_tides_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Read seven G451 outputs at fixed sites to recover exterior Newtonian tides. No evolution, dumps or backups." >policy.txt
cp "$parent"/{expansion.json,snapshots.txt,mode_forces.json,sources.sha256} .
cp "$parent/checks.json" archive.json
cp "$parent/fields.csv" previous.csv
cp "$parent/artifacts.sha256" parent.sha256
for f in g451_tides g451_env g451_envnext g451_six g451_expansion g451_mode_forces g451_paired_force g451_box_expansion \
    g451_gas_peaks g451_birth_conditions peak_uniform_force ramses_snapshot_units \
    lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done
sha256sum job.sbatch *.py *.txt *.json previous.csv parent.sha256 sources.sha256 >inputs.sha256
while read -r stage l q; do
    for p in "$l" "$q"; do
        if [[ $p == q_only && $stage == step621 ]]; then continue; fi
        [[ "$p" == "$base"/runs/g451_"$stage"_*/output_*/data_*.h5 && -f "$p" && ! -L "$p" ]]
        dir=$(dirname "$(dirname "$p")")
        (cd "$dir"
         test -f COMPLETE
         test ! -e FAILED
         grep -Fq "  ${p#"$dir"/}" checkpoint.sha256
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    done
done <snapshots.txt
/home/kjhan/miniconda3/bin/python -sB g451_tides.py
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 parent.sha256 sources.sha256 snapshots.txt tides.csv checks.csv >artifacts.sha256
echo G451_TIDES_VERIFIED >COMPLETE
