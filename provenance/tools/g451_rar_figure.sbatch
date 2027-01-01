#!/bin/bash
#SBATCH --job-name=rar-g451-rar-figure
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_rar_figure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_rar_figure_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $# == 2 && $1 =~ ^[a-f0-9]{40}$ && $2 =~ ^[1-9][0-9]*$ ]]
rev=$1
source_dir=$base/analysis/g451_joint_measure_$2
out=$base/analysis/g451_rar_figure_$SLURM_JOB_ID
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_rar_figure.sbatch)
test ! -e "$source_dir/FAILED"
grep -Fxq 'G451_JOINT_RAR_VERIFIED measure ready' "$source_dir/COMPLETE"
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
printf '%s\n' 'Read only the verified compact G451 measurement. Zero snapshots and backups.' >policy.txt
for module in g451_rar_figure g451_first_rar_observer g451_l13_history g451_l13_resume_guard \
    g451_sparc g451_z49_registration ngc2403_radial_contrast ramses_snapshot_units \
    rar_zoom_force_convergence rar_zoom_matched_rar; do
    show "$module.py" >"$module.py"
done
sha256sum "$source_dir"/{COMPLETE,artifacts.sha256} >parents.sha256
sha256sum job.sbatch revision.txt policy.txt *.py parents.sha256 >inputs.sha256
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export MPLBACKEND=Agg MPLCONFIGDIR="$out/mpl" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB g451_rar_figure.py "$source_dir" rar.pdf >pages.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
products=(inputs.sha256 pages.json)
if [[ -s rar.pdf ]]; then products+=(rar.pdf); fi
sha256sum "${products[@]}" >artifacts.sha256
echo G451_RAR_FIGURE_CHECKED >COMPLETE
