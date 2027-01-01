#!/bin/bash
#SBATCH --job-name=rar-z9-thermal-recheck
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_thermal_recheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_thermal_recheck_%j.err
set -Eeuo pipefail
umask 077
rev=$1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
source_run=$base/runs/peak_z9_trace_replay_V0dyXo7a
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/peak_z9_thermal_recheck.sbatch)
(cd "$source_run"
 grep -Fxq 1893802 jobid.txt
 test -f DIAGNOSTIC
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
out=$base/analysis/peak_z9_thermal_recheck_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum "$source_run"/{artifacts.sha256,logs.sha256,inputs.sha256,DIAGNOSTIC} >parents.sha256
for unit in peak_z9_audit peak_z9_trace g434_qumond_parent_target g434_matched_density \
    g434_matched_thermal lcdm_g434_mode_pairs lcdm_g434_trace_density rar_zoom_source \
    lcdm_g205_spatial_refinement_z49 ramses_snapshot_units analyze_qumond_spherical_reference; do
    show "provenance/tools/$unit.py" >"$unit.py"
done
for unit in check_qumond_cosmo_step check_grafic_zoom_reader; do
    show "tests/$unit.py" >"$unit.py"
done
for rank in {0..15}; do ln -s "$source_run/rank_$rank.log" .; done
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB peak_z9_audit.py parent9_half wide_traced >transport.json
"$py" -sB -c 'import json; q=json.load(open("precision.json")); assert q["thermal_mismatches"] == len(q["verified_roundoff"]) == 9 and q["nonpositive_count"] == 0'
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 *.py transport.json precision.json >artifacts.sha256
echo Z9_FIRST_KICK_ROUNDOFF_AUDITED >COMPLETE
