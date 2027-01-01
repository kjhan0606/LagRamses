#!/bin/bash
#SBATCH --job-name=rar-g451-proper-rotation-history
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:03:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_proper_rotation_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_proper_rotation_history_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_proper_rotation_history.sbatch)
out=$base/analysis/g451_proper_rotation_history_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
for name in g451_proper_rotation_history g451_rotation_extent ramses_snapshot_units zoom_paired_ages; do
    show "tools/$name.py" >"$name.py"
done
stage(){
    local source=$1 file=$2 target=$3
    show "results/$source/$file" >"$target"
    show "results/$source/artifacts.sha256" | awk -v f="$file" -v t="$target" '$2==f{print $1 "  " t}' |
        sha256sum --strict --status -c -
}
stage g451_centre_rings_1860326 centre_rings.json centre_rings.json
stage g451_radial_flow_1860365 spheres.json spheres.json
stage g451_pair_update_1890162 measurements.json paired_z49.json
q39=$base/analysis/g451_z39_q_diagnosis_1913386
grep -Fxq G451_Q39_AND_HLLC_DIAGNOSTIC_VERIFIED "$q39/COMPLETE"
(cd "$q39"; awk '$2=="result.json"' artifacts.sha256 | sha256sum --strict --status -c -)
show results/g451_z39_q_diagnosis_1913386/result.json >qumond_z39.json
cmp qumond_z39.json "$q39/result.json"
show results/g451_z39_radial_flow_1913386/verified_info.txt >qumond_z39_info.txt
sha256sum *.py job.sbatch revision.txt centre_rings.json spheres.json paired_z49.json \
    qumond_z39.json qumond_z39_info.txt >inputs.sha256
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE \
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -sB \
    g451_proper_rotation_history.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt inputs.sha256 summary.json rings.csv >artifacts.sha256
echo "G451_PROPER_ROTATION_HISTORY_VERIFIED" >COMPLETE
