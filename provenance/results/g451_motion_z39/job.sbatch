#!/bin/bash
#SBATCH --job-name=rar-g451-motion-z39
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:03:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_motion_z39_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_motion_z39_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $1 =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
rev=$1
fixed=8307f9dc7769b39683077531b5f7311ef5ae0bee
out=$base/analysis/g451_motion_z39_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
git -C "$repo" archive "$rev:provenance/results/g451_motion_z39" |tar -x
cmp job.sbatch "$0"
echo "$rev" >revision.txt
sha256sum --strict --status -c headers.sha256
age=$base/analysis/g451_rotation_age_1923301
(cd "$age";grep -Fxq G451_ROTATION_AGE_VERIFIED COMPLETE;sha256sum -c --strict --status artifacts.sha256 parents.sha256)
cmp "$age/comparison.json" comparison.json
mkdir g451_motion_z39 g451_background_acceleration_20270101
cp comparison.json measure.py *.info g451_motion_z39/
git -C "$repo" show "$fixed:provenance/results/g451_background_acceleration_20270101/relative_gravity.json" >g451_background_acceleration_20270101/relative_gravity.json
for i in 1899844 1890162 1923299;do
    d=g451_pair_update_$i
    mkdir "$d"
    for f in report.json measurements.json;do
        git -C "$repo" show "$fixed:provenance/results/$d/$f" >"$d/$f"
        cmp "$d/$f" "$base/analysis/$d/$f"
    done
    read -r stage l q <"$base/analysis/$d/snapshots.txt"
    for m in l q;do
        p=${!m};h=${p/data_/info_};h=${h%.h5}.txt
        grep -Fxq "$(sha256sum "$h")" "$base/analysis/$d/sources.sha256"
        grep -E '^ *(H0|omega_m|omega_k|omega_l|aexp) *=' "$h" |cmp - "${i}_$m.info"
    done
done
sha256sum */* *.info *.py *.sbatch headers.sha256 comparison.json revision.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB g451_motion_z39/measure.py >motion.json
sha256sum --strict --status -c inputs.sha256 headers.sha256
sha256sum inputs.sha256 revision.txt job.sbatch motion.json comparison.json >artifacts.sha256
echo G451_MOTION_Z39_VERIFIED >COMPLETE
