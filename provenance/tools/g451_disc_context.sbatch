#!/bin/bash
#SBATCH --job-name=rar-g451-disc-z29
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --nice=100
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_disc_context_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_disc_context_%j.err
# Observe the original G451 stellar records. No integration depends on this analysis.
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $# == 4 && $1 =~ ^[0-9a-f]{40}$ && $2 =~ ^[1-9][0-9]*$ && $3 =~ ^[1-9][0-9]*$ ]]
rev=$1 previous=$2 watch=$3 stage=$4 id=$SLURM_JOB_ID
[[ $stage =~ ^z(29|24|19|14|9|7|4|3|2|1|0)$ && $previous != "$watch" && $watch != "$id" ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_disc_context.sbatch)
out=$base/analysis/g451_disc_context_$id
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$*" >request.txt
echo 'Read the verified G451 stellar census and SPARC. No new snapshots or backups.' >policy.txt
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$out/mpl" MPLBACKEND=Agg TMPDIR="$out"
py=/home/kjhan/miniconda3/bin/python
modules=(g451_disc_context g451_z29_transfer test_g451_disc_context g451_l13_history g451_z49_registration
    g451_first_rar_observer g451_joint_rar g451_gas_weights g451_selection g451_rotation_shape
    g451_force_ordering g451_pressure g451_radial_purity analyze_qumond_spherical_reference
    g451_equal_acceleration g451_sky_rotation g451_galaxy_figure zoom_stellar_groups
    lcdm_g205_spatial_refinement_z49 rar_zoom_gas_rotation rar_zoom_matched_rar rar_zoom_force_convergence
    ngc2403_radial_contrast ramses_snapshot_units test_g451_equal_acceleration test_g451_sparc
    g451_sparc g451_l13_resume_guard)
for name in "${modules[@]}";do show "$name.py" >"$name.py";done
ln -s "$base/analysis/sparc_reconstruct_448184/candidate_rows.csv" .
ln -s "$project/data/sparc/SPARC_Lelli2016c.mrt" .
ln -s "$project/data/sparc/MassModels_Lelli2016c.mrt" .
sha256sum revision.txt job.sbatch request.txt policy.txt *.py candidate_rows.csv *.mrt >inputs.sha256
"$py" -sB -m unittest -v test_g451_disc_context test_g451_sparc >tests.txt 2>&1
"$py" -sB g451_disc_context.py "$base" "$previous" "$watch" "$stage" >summary.json
"$py" -IsB - <<'PY' >successor.txt
import json
import sys
s=json.load(open('summary.json'))
for m,r in s['models'].items():
    print(m,r['status'],len(r['intervals']),file=sys.stderr)
n=s['next']
print('end 0 0' if n is None else ' '.join([n['stage'],n['pair'],n['watch']]))
PY
sha256sum --strict --status -c inputs.sha256
read -r target pair child <successor.txt
echo end >next.txt
if [[ $target != end ]];then
    [[ $child =~ ^[1-9][0-9]*$ && $pair =~ ^[1-9][0-9]*$ && $child != "$watch" && $child != "$id" ]]
    origin=$base/analysis/g451_stellar_watch_pair_$pair
    grep -Fxq "$child" "$origin/job.txt"
    grep -Fxq "$watch" "$origin/parent.txt"
    name=rar-g451-disc-$target
    pending=$(squeue -u "$USER" -h -n "$name" -o '%i')
    test -z "$pending"
    # Only the independent analysis follows the stellar observer. If its
    # output already exists, the next reader verifies the entire receipt.
    waitfor=$id
    if ! grep -Fxqs "G451_STELLAR_WATCH_VERIFIED $target" "$base/analysis/g451_stellar_watch_$child/COMPLETE";then
        waitfor=$id:$child
    fi
    claim=$base/analysis/g451_disc_context_watch_$child
    mkdir "$claim"
    cp job.sbatch revision.txt "$claim/"
    echo "$id" >"$claim/parent.txt"
    for key in $(compgen -e);do
        case "$key" in SLURM_*|SLURMD_*|SBATCH_*) unset "$key";;esac
    done
    args=(--parsable --kill-on-invalid-dep=yes --job-name="$name" --dependency="afterok:$waitfor"
          --chdir="$claim" "$claim/job.sbatch" "$rev" "$watch" "$child" "$target")
    sbatch --test-only "${args[@]}" >"$claim/plan.txt" 2>&1
    next=$(sbatch "${args[@]}")
    [[ $next =~ ^[1-9][0-9]*$ ]]
    echo "$next" >"$claim/job.txt"
    echo "$target $child $next" >next.txt
    scontrol write batch_script "$next" - |cmp - job.sbatch
fi
sha256sum revision.txt job.sbatch request.txt policy.txt inputs.sha256 tests.txt \
    summary.json successor.txt next.txt >artifacts.sha256
echo "G451_DISC_CONTEXT_VERIFIED $stage" >COMPLETE
