#!/bin/bash
#SBATCH --job-name=rar-g434-resolve
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_resolve_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_resolve_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_resolve.sbatch)
q=$base/runs/qumond_g434_sources_1765639
hist=$base/analysis/g434_qhistory_1792599
m1=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008/ic_refmap
m2=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
out=$base/analysis/g434_resolve_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
free=$(df -B1 --output=avail . | tail -1)
test "$free" -gt 1073741824
echo "Mode $mode. Existing Group 434 mass fields only. Zero snapshots or backups. 1 GiB allowance, free bytes $free." >policy.txt
(cd "$hist"
 grep -Fxq G434_Q_HISTORY_LOGS_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256
 cmp history.json <(show results/g434_qhistory_1792599/history.json))
(cd "$q"
 grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
 grep -Fxq '09d5c4d099aef63ef7c408f7e43adb5a8ad17491ca96f5dcf4202f80defddff0  output_00005/data_00005.h5' checkpoint.sha256
 sha256sum --strict --status -c checkpoint.sha256)
printf '%s  %s\n' \
    7c6889848c3dce8ed3e2208479015e17644ccf2b23e99d09bdb05a88bafa84d8 "$m1" \
    f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$m2" \
    9c8129f076d0272c67baf823c4f04570d72383b4c1afefe053bb23a5f9926e49 "$q/output_00005/info_00005.txt" >inputs.sha256
args=("$m1" "$m2" thermal.json "$q/output_00005/data_00005.h5")
case "$mode" in
qumond)
    # The historical pair provides a QUMOND mass cross-check only.
    show results/g434_fullphysics_pair_1767891/thermal.json >thermal.json
    ;;
pair)
    pair_id=${3:?Pass the dependent pair job ID}
    [[ $pair_id =~ ^[0-9]+$ ]]
    p=$base/analysis/g434_work_pair_$pair_id
    l=$base/runs/g434_work_match_L461JoC1
    (cd "$p"
     grep -Fxq G434_WORK_PAIR_DIAGNOSTICS_VERIFIED COMPLETE
     grep -Fxq "$rev" revision.txt
     cmp job.sbatch <(show tools/g434_work_pair.sbatch)
     grep -Fqx "$(sha256sum "$l/checkpoint.sha256")" inputs.sha256
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    (cd "$l"
     grep -Fxq 1793781 jobid.txt
     grep -Fxq dc047d58e89f45f165a88b6df7bb17b5f0555734 revision.txt
     grep -Fxq G434_WORK_MATCHED_THERMAL_CHECKS COMPLETE
     grep -Fxq matched_thermal_checks_passed thermal.txt
     test ! -e HOLD
     test ! -e FAILED
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    cp "$p/thermal.json" .
    args+=("$l/trial/output_00001/data_00001.h5")
    sha256sum "$p/artifacts.sha256" "$l/checkpoint.sha256" "$l/artifacts.sha256" >>inputs.sha256
    ;;
*) exit 2;;
esac
git -C "$repo" archive "$rev" -- provenance/tools/{g434_resolve,g434_matched_thermal,qumond_remap_fft,qumond_remap_source,paired_composite,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum job.sbatch revision.txt policy.txt thermal.json provenance/tools/*.py "$hist/artifacts.sha256" "$q/checkpoint.sha256" >>inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    provenance/tools/g434_resolve.py "${args[@]}" > fields.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch policy.txt thermal.json fields.json >artifacts.sha256
echo G434_FIXED_FIELDS_MEASURED > COMPLETE
