#!/bin/bash
#SBATCH --job-name=rar-g451-paired-sparc
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_paired_sparc_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_paired_sparc_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
py=/home/kjhan/miniconda3/bin/python
[[ $# == 2 && $1 =~ ^[0-9a-f]{40}$ && $2 =~ ^(verify|[1-9][0-9]*)$ ]]
[[ $SLURM_JOB_ID =~ ^[1-9][0-9]*$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
rev=$1
watch=$2
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_paired_sparc.sbatch)
out=$base/analysis/g451_paired_sparc_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
export MPLCONFIGDIR="$out/mpl"
free=$(df --output=avail -B1 . |tail -1)
(( free > 67108864 ))
printf 'G451 and SPARC tables only. Zero snapshots and backups. Budget 64 MiB. Free bytes %s.\n' "$free" >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$watch" >request.txt
modules=(g451_paired_sparc test_g451_paired_sparc verify_g451_paired_sparc g451_stellar_watch
    test_g451_stellar_watch test_g451_watch_contrasts g451_epoch_contrasts g451_z29_transfer
    g451_first_rar_observer g451_z49_registration g451_l13_history g451_rotation_extent
    g451_z29_rotation peak_qpp_p3_epoch g451_joint_rar g451_gas_weights g451_selection
    g451_rotation_shape g451_force_ordering g451_pressure g451_radial_purity
    analyze_qumond_spherical_reference g451_equal_acceleration g451_sky_rotation g451_galaxy_figure
    zoom_stellar_groups lcdm_g205_spatial_refinement_z49 rar_zoom_gas_rotation rar_zoom_matched_rar
    rar_zoom_force_convergence ngc2403_radial_contrast ramses_snapshot_units test_g451_equal_acceleration
    test_g451_sparc g451_sparc g451_l13_resume_guard)
for name in "${modules[@]}";do show "$name.py" >"$name.py";done
sparc=$base/analysis/g451_sparc_1923559
grep -Fxq G451_SPARC_REFERENCE_VERIFIED "$sparc/COMPLETE"
sha256sum "$sparc"/{candidate_rows.csv,*.mrt,reference.json} >sources.sha256
sha256sum job.sbatch revision.txt request.txt policy.txt *.py sources.sha256 >inputs.sha256
"$py" -sB -m unittest -v test_g451_paired_sparc test_g451_watch_contrasts test_g451_sparc >tests.log 2>&1
if [[ $watch == verify ]];then
    "$py" -sB verify_g451_paired_sparc.py "$base/analysis" "$sparc" >comparison.json
else
    "$py" -sB g451_paired_sparc.py "$base/analysis" "$watch" "$sparc" >comparison.json
fi
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum revision.txt request.txt policy.txt inputs.sha256 sources.sha256 job.sbatch tests.log comparison.json >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo "G451_PAIRED_SPARC_VERIFIED $watch" >COMPLETE
