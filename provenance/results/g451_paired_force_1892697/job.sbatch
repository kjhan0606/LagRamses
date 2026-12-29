#!/bin/bash
#SBATCH --job-name=rar-g451-force
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_paired_force_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_paired_force_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_paired_force.sbatch)
out=$base/analysis/g451_paired_force_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_paired_force g451_birth_conditions peak_uniform_force lcdm_g205_spatial_refinement_z49 ramses_snapshot_units zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done
for pair in g451_tracer_flow_1891897/snapshots.txt g451_tracer_flow_1891897/rates.json g451_moments_1892394/moments.json; do
    f=${pair##*/}
    show "results/$pair" >"$f"
    show "results/${pair%/*}/artifacts.sha256" |grep -F "  $f" |sha256sum --strict --status -c -
done
/home/kjhan/miniconda3/bin/python -sB -c 'import g451_paired_force'
while read -r name l q; do
    if [[ $l == q_only ]]; then continue; fi
    for p in "$l" "$q"; do
        [[ $p == "$base"/runs/g451_"$name"_*/output_*/data_*.h5 && -f $p && ! -L $p ]]
        dir=$(dirname "$(dirname "$p")")
        (cd "$dir"; test -f COMPLETE; test ! -e FAILED
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        sha256sum "$dir"/{artifacts.sha256,checkpoint.sha256,summary.json} >>sources.sha256
        grep -Fq "  ${p#"$dir"/}" "$dir/checkpoint.sha256"
        sha256sum "$dir/effective.nml" >>sources.sha256
    done
done <snapshots.txt
sha256sum *.py rates.json moments.json sources.sha256 snapshots.txt revision.txt job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_paired_force.py | tee diagnostics.txt
sha256sum --status --strict -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt inputs.sha256 sources.sha256 snapshots.txt diagnostics.txt paired.json >artifacts.sha256
echo G451_PAIRED_FORCE_VERIFIED >COMPLETE
