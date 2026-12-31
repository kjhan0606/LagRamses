#!/bin/bash
#SBATCH --job-name=rar-g451-shared-ic-fields
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_shared_ic_fields_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_shared_ic_fields_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
model=$2
[[ $# == 4 && $rev =~ ^[a-f0-9]{40}$ && $model =~ ^[lq]$ ]]
[[ $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_shared_ic_fields.sbatch)
reference=$base/initial_conditions/g451_seed_pair_$3
candidate=$base/initial_conditions/g451_l13_ic_pair_$4
grep -Fxq G451_SHARED_NOISE_Z99_PAIR_VERIFIED "$reference/COMPLETE"
if [[ $model == q || -e $candidate/COMPLETE ]]; then
    (cd "$candidate"; grep -Fxq G451_L13_IC_PAIR_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    paired=true
else
    # The active generator checks the ΛCDM files before it begins the QUMOND member.
    grep -Fxq ' - Done!' "$candidate/l/music.log"
    [[ -s $candidate/thread_phase.json && -s $candidate/l.json && -s $candidate/q/music.log ]]
    paired=false
fi
out=$base/analysis/g451_shared_ic_fields_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
printf '%s\n' "read-only comparison of the level-12 fields on 2015 traced parent cells. No snapshots or backups." >policy.txt
for name in g451_shared_ic_fields g451_grafic_cutoff lcdm_g434_music_replay \
    zoom_target_grids dwarf_zoom_regions dwarf_enclosure rar_dwarf_rank; do
    show "$name.py" >"$name.py"
done
module purge
unset PYTHONPATH LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB g451_shared_ic_fields.py fields "$model" >selected_fields.txt
readarray -t files <selected_fields.txt
for name in "${files[@]}"; do
    field="$model/ics/level_012/$name"
    awk -v f="$field" '$2==f{print; n++} END{if(n!=1)exit 1}' "$reference/fields.sha256" >>reference.sha256
    if [[ $paired == true ]]; then
        awk -v f="$field" '$2==f{print; n++} END{if(n!=1)exit 1}' "$candidate/fields.sha256" >>paired.sha256
    fi
    sha256sum "$candidate/$field" >>measured.sha256
done
(cd "$reference"; sha256sum --strict --status -c "$out/reference.sha256")
if [[ $paired == true ]]; then
    sed "s|  $candidate/|  |" measured.sha256 >measured_relative.sha256
    cmp paired.sha256 measured_relative.sha256
fi
for parent in "$reference" "$candidate"; do
    sha256sum "$parent"/{points.txt,"$model.json","$model/music.conf","$model/music.conf_log.txt",revision.txt} >>parents.sha256
done
sha256sum "$reference"/{artifacts.sha256,fields.sha256} >>parents.sha256
if [[ $paired == true ]]; then
    sha256sum "$candidate"/{artifacts.sha256,fields.sha256} >>parents.sha256
fi
"$py" -sB g451_shared_ic_fields.py "$reference" "$candidate" "$model" >comparison.json
sha256sum --strict --status -c measured.sha256 parents.sha256
sha256sum job.sbatch revision.txt policy.txt selected_fields.txt ./*.py reference.sha256 \
    measured.sha256 parents.sha256 comparison.json >artifacts.sha256
printf 'G451_SHARED_IC_FIELDS_VERIFIED %s\n' "$model" >COMPLETE
