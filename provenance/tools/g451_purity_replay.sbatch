#!/bin/bash
#SBATCH --job-name=rar-g451-purity-replay
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_purity_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_purity_replay_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
if [[ $# == 2 && $2 == paired ]]; then
    [[ $rev =~ ^[a-f0-9]{40}$ && $SLURM_JOB_ID =~ ^[1-9][0-9]*$ ]]
    [[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 && $SLURM_MEM_PER_NODE == 3072 ]]
    [[ $(dirname "$0") == "$base/analysis/g451_rar_inputs_$SLURM_JOB_ID" ]]
else
    [[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
fi
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_purity_replay.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_purity_replay_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'L12 CDM at two gas peaks, one existing snapshot, zero new dumps or backups.' >policy.txt
for name in g451_purity_replay test_g451_purity_replay g451_radial_purity test_g451_radial_purity ramses_snapshot_units; do
    show "tools/$name.py" >"$name.py"
done
for name in snapshots.txt snapshots.sha256 resolution.json artifacts.sha256; do
    show "results/g451_overdensity_1911018/$name" >"$name"
done
mv artifacts.sha256 original.sha256
awk '$2=="resolution.json" || $2=="snapshots.sha256" || $2=="snapshots.txt"' original.sha256 >reference.sha256
grep -q 'resolution.json$' reference.sha256
grep -q 'snapshots.sha256$' reference.sha256
sha256sum --strict --status -c reference.sha256
read -r stage l q extra <snapshots.txt
[[ $stage == step621 && -z $extra && $l == "$base/runs/g451_step621_l_1804836/output_00004/data_00004.h5" ]]
[[ -f $l && ! -L $l && $(realpath "$l") == "$l" ]]
awk -v path="$l" '$2==path' snapshots.sha256 >native.sha256
info=$(dirname "$l")/info_00004.txt
[[ -f $info && ! -L $info && $(realpath "$info") == "$info" ]]
printf '%s  %s\n' 76931b026dbc8bbcad4f377873d14747b2726118acd99f4f3dd5b01ddc0bd376 "$info" >>native.sha256
[[ $(wc -l <native.sha256) == 2 ]]
sha256sum --strict --status -c native.sha256
sha256sum job.sbatch revision.txt policy.txt *.py snapshots.txt resolution.json original.sha256 reference.sha256 \
    native.sha256 snapshots.sha256 >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_radial_purity test_g451_purity_replay >tests.log 2>&1
"$py" -sB g451_purity_replay.py >apertures.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 tests.log apertures.json >artifacts.sha256
echo G451_CDM_APERTURE_REPLAY_VERIFIED >COMPLETE
