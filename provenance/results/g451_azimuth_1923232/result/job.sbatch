#!/bin/bash
#SBATCH --job-name=rar-g451-azimuth
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_azimuth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_azimuth_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_azimuth.sbatch)
out=$base/analysis/g451_azimuth_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
low=$base/runs/g451_force_clock_1900095
high=$base/runs/g451_force_clock_1900184
q=$base/analysis/g451_same_plane_1921516
for f in g451_azimuth test_g451_azimuth g451_force_clock_check g451_force_points rar_zoom_ring_forces \
    rar_zoom_gas_rotation ramses_snapshot_units ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49; do
    show "tools/$f.py" >"$f.py"
done
show results/g451_force_clock_pair_1900233/parents.sha256 >parents.sha256
grep -Fxq 1900109 "$low/claimed/jobid"
grep -Fxq 1900197 "$high/claimed/jobid"
for d in "$low" "$high"; do
    (cd "$d"
     test ! -e FAILED
     grep -Fxq G451_FORCE_CLOCK_MEASURED COMPLETE
     grep -E '  (clock_cells.txt|geometry.json)$' inputs.sha256 | sha256sum --strict --status -c -
     sha256sum --strict --status -c samples.sha256)
    sha256sum "$d"/{clock_cells.txt,geometry.json} >>parents.sha256
done
test ! -e "$q/FAILED"
grep -Fxq G451_SAME_PLANE_VERIFIED "$q/COMPLETE"
for f in comparison.json geometry.json clock_cells.txt artifacts.sha256 inputs.sha256; do
    cmp "$q/$f" <(show "results/g451_same_plane_1921516/$f")
done
(cd "$q"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
sha256sum "$q"/{COMPLETE,artifacts.sha256,inputs.sha256,comparison.json,geometry.json,lcdm_geometry.json,checkpoint_sample.npy,clock_cells.txt} >>parents.sha256
sha256sum --strict --status -c parents.sha256
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum job.sbatch revision.txt parents.sha256 *.py >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_azimuth >tests.txt 2>&1
"$py" -sB g451_azimuth.py "$low" "$high" "$q" >report.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
for d in "$low" "$high"; do (cd "$d"; sha256sum --strict --status -c samples.sha256); done
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 tests.txt angles.csv report.json >artifacts.sha256
echo G451_AZIMUTH_VERIFIED >COMPLETE
