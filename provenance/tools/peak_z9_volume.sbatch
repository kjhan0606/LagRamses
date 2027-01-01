#!/bin/bash
#SBATCH --job-name=rar-z9-volume
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_volume_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_volume_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_volume.sbatch)
out=$base/analysis/peak_z9_volume_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'All Eulerian centres at z~9. Read validated parent outputs only. No dumps, restarts or backups.' >policy.txt
show tools/peak_z9_pair.sh >pair.sh
roots=(q l)
volume_args=()
if [[ ${2:-} == timestep ]]; then
    [[ $# == 6 && $3 =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_parent9_[a-zA-Z0-9]{8}$ ]]
    [[ $5 =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_parent9_half_[a-zA-Z0-9]{8}$ ]]
    [[ $4 =~ ^[1-9][0-9]*$ && $6 =~ ^[1-9][0-9]*$ && $4 != "$6" ]]
    bash pair.sh "$repo" "$base" q-only
    ln -s "$3" coarse
    ln -s "$5" half
    for key in coarse half; do
        if [[ $key == coarse ]]; then
            job=$4
            marker='PARENT_Z9_VERIFIED q'
        else
            job=$6
            marker=Z9_HALF_PARENT_VERIFIED
        fi
        (cd "$key"
         test ! -e FAILED
         grep -Fxq "$job" jobid.txt
         grep -Fxq "$rev" revision.txt
         grep -Fxq "$marker" COMPLETE
         cmp job.sbatch <(show tools/peak_z9_wide.sbatch)
         sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256
         /home/kjhan/miniconda3/bin/python -sB - <<'PY'
import json
from pathlib import Path

audit = json.loads(Path("precision.json").read_text())
assert audit["precision"] == "wide_traced" and audit["nonpositive_count"] == 0
assert audit["thermal_mismatches"] == len(audit["verified_roundoff"])
PY
        )
    done
    test coarse/ic8 -ef half/ic8
    cmp coarse/ramses_final3d half/ramses_final3d
    sed 's/^ nstepmax=1500$/ nstepmax=3000/' coarse/effective.nml | cmp - half/effective.nml
    roots=(q coarse half)
    volume_args=(timestep)
elif [[ $# == 3 ]];then
    [[ $2 =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_parent9_newton_[a-zA-Z0-9]{8}$ && $3 =~ ^[0-9]+$ ]]
    bash pair.sh "$repo" "$base"
    ln -s "$2" n
    (cd n
     test ! -e FAILED
     grep -Fxq "$3" jobid.txt
     grep -Fxq Z9_NEWTON_PARENT_VERIFIED COMPLETE
     grep -Fxq aced09649d65b7f120789508a8121f2240c4c9a2 revision.txt
     cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_z9_wide.sbatch")
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
    cmp q/ramses_final3d n/ramses_final3d
    test q/ic8 -ef n/ic8
    sed 's/^ use_mond=.true.$/ use_mond=.false./' q/effective.nml |cmp - n/effective.nml
    roots+=(n)
else
    test "$#" == 1
    bash pair.sh "$repo" "$base"
fi
for name in g451_expansion g451_box_expansion zoom_paired_ages lcdm_g434_trace_density \
    ramses_snapshot_units lcdm_g205_spatial_refinement_z49 g434_matched_density lcdm_g434_mode_pairs \
    rar_zoom_source analyze_qumond_spherical_reference peak_z9_flow peak_z9_peaks peak_z9_volume;do
    show "tools/$name.py" >"$name.py"
done
show results/peak_z9_peaks_1798823/catalogue.npz >catalogue.npz
show results/peak_z9_peaks_1798823/artifacts.sha256 |grep '  catalogue.npz$' |sha256sum --strict --status -c -
show results/peak_linear_compare_1798822/modes.csv >modes.csv
show results/peak_linear_compare_1798822/gas.sha256 >gas.sha256
sha256sum --strict --status -c gas.sha256
readlink -f "${roots[@]}" >parents.txt
sha256sum job.sbatch policy.txt revision.txt parents.txt *.py pair.sh catalogue.npz modes.csv gas.sha256 >inputs.sha256
for root in "${roots[@]}";do
    sha256sum "$root"/{inputs,artifacts,logs}.sha256 "$root"/summary.json >>inputs.sha256
done
/home/kjhan/miniconda3/bin/python -sBu peak_z9_volume.py "${volume_args[@]}" >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch policy.txt revision.txt parents.txt inputs.sha256 progress.txt volume.json >artifacts.sha256
echo "Z9_VOLUME_VERIFIED ${roots[*]}" >COMPLETE
