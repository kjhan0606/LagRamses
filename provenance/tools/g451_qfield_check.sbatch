#!/bin/bash
#SBATCH --job-name=rar-g451-qfield-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_qfield_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_qfield_check_%j.err
# Compare the diagnostic to the production field without any new evolution.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
src=$base/runs/g451_qfield_1900358
old=$base/runs/g451_step621_q_1804835
orig=$base/runs/g451_extend_q_1804769
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_qfield_check.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_qfield_check_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
(cd "$src";grep -Fxq 'G451_QFIELD_MEASURED' COMPLETE
 grep -Fxq 1900367 claimed/jobid
 grep -Fxq fad83fa025383b92008d50dbcd0910f64dbd8d9b revision.txt
 sha256sum --strict --status -c artifacts.sha256 parents.sha256 inputs.sha256 samples.sha256 logs.sha256)
(cd "$old";sha256sum --strict --status -c artifacts.sha256 logs.sha256)
(cd "$orig";sha256sum --strict --status -c artifacts.sha256)
sha256sum "$src"/{artifacts,parents,inputs,samples,logs}.sha256 "$old"/{artifacts,logs}.sha256 "$orig"/{artifacts.sha256,summary.json} >parents.sha256
for f in g451_qfield_check g451_force_points g451_force_clock_check rar_zoom_ring_forces \
         rar_zoom_gas_rotation ramses_snapshot_units ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49;do
    show "provenance/tools/$f.py" >"$f.py"
    case $f in g451_qfield_check|g451_force_clock_check) ;; *) cmp "$f.py" "$src/$f.py";; esac
done
for f in check_qumond_cosmo_step check_grafic_zoom_reader;do show "tests/$f.py" >"$f.py";done
show provenance/results/g451_paired_force_1892697/paired.json >prior.json
echo '2108bc87e0ca935fcc370d7932b838e5ec28ccce1fad650a8a9b7a941a32ee4b  prior.json'|sha256sum --strict --status -c -
sha256sum job.sbatch revision.txt parents.sha256 *.py prior.json >inputs.sha256
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_qfield_check.py "$src" "$old" >report.json
cat report.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 inputs.sha256 levels.csv rings.csv report.json >artifacts.sha256
echo G451_QFIELD_CHECKED >COMPLETE
