#!/bin/bash
#SBATCH --job-name=rar-g451-clock-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_force_clock_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_force_clock_pair_%j.err
# Analyze the recorded leaves without opening a new simulation.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_force_clock_pair.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
src=$base/runs/g451_force_clock_1900095
other=$base/runs/g451_force_clock_1900184
out=$base/analysis/g451_force_clock_pair_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
(cd "$src"; grep -Fxq 1900109 claimed/jobid;grep -Fxq G451_FORCE_CLOCK_MEASURED COMPLETE
 test ! -e FAILED
 echo "e274433c83d08fabe4d5df9d62cf7d7d7c99856a1e34d307e91c78f7b780bd11  inputs.sha256"|sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256 samples.sha256 logs.sha256)
sha256sum "$src"/{COMPLETE,artifacts.sha256,inputs.sha256,samples.sha256,logs.sha256} >parents.sha256
(cd "$other";grep -Fxq 1900197 claimed/jobid;grep -Fxq G451_FORCE_CLOCK_MEASURED COMPLETE
 test ! -e FAILED
 echo "15f233e9de01bcd9672a1132e6c5bbe35f857a1b9027b299adecf3bfa30621bb  inputs.sha256"|sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256 samples.sha256 logs.sha256)
sha256sum "$other"/{COMPLETE,artifacts.sha256,inputs.sha256,samples.sha256,logs.sha256} >>parents.sha256
for f in g451_force_clock_check g451_force_clock_pair g451_force_points rar_zoom_ring_forces rar_zoom_gas_rotation \
    ramses_snapshot_units ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49;do
    show "provenance/tools/$f.py" >"$f.py"
    if [[ $f != g451_force_clock_check && $f != g451_force_clock_pair ]];then cmp "$f.py" "$src/$f.py";fi
done
for f in check_qumond_cosmo_step check_grafic_zoom_reader;do show "tests/$f.py" >"$f.py";done
show provenance/results/g451_l4_check_1897595/history8.json >history8.json
echo '2f59a38630c59750971ba3538393fa2163eceaec94d43a89b2d075d8bb795b26  history8.json'|sha256sum --strict --status -c -
show provenance/results/g451_l4_check_1897595/history32.json >history32.json
echo '0b8855052e92c3f7e3bbef6e38ecdffc14c42f97bced224356eaaf1f6e5fd7b6  history32.json'|sha256sum --strict --status -c -
sha256sum job.sbatch revision.txt parents.sha256 *.py history8.json history32.json >inputs.sha256
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_force_clock_pair.py "$src" "$other" >report.json
echo 'a55887f856a49a80464fa112513fe97e358211439340a6340f9214bebae71f35  rings8.csv'|sha256sum --strict --status -c -
cat report.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 inputs.sha256 paired.csv rings8.csv rings32.csv report.json >artifacts.sha256
echo G451_FORCE_CLOCK_PAIRED >COMPLETE
