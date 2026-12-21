#!/bin/bash
#SBATCH --job-name=rar-force-waves
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=14G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_waves_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_waves_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_force_waves.sbatch)
out=$base/analysis/peak_force_waves_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_force_bulk_plan_2026-12-21.md >plan.md
mode=${2:-early}
echo "Newtonian fields at $mode force matches in the two parent boxes. No evolution, dumps or backups. 512 MiB allowance." >policy.txt
show tools/peak_force_waves.py >task.py
show tools/peak_gas_gravity.py >peak_gas_gravity.py
for name in peak_l13_matter lcdm_g434_trace_density lcdm_g434_music_replay peak_uniform_force peak_z9_gravity peak_z9_peaks peak_z9_flow lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show tools/$name.py >"$name.py"
done
case "$mode" in
early)
    ln -s "$base/runs/peak_reference_epoch_1781089" q
    ln -s "$base/runs/peak_reference_epoch_1781202" l
    d=results/peak_force_grid_1799427
    for f in matches.npz shifts.csv summary.json inputs.sha256;do
        show "$d/$f" >"$f"
        show "$d/artifacts.sha256" |awk -v f="$f" '$2==f'|sha256sum --strict --status -c -
    done
    mv summary.json prior.json
    mv inputs.sha256 prev.sha256
    for b in q l;do
        (cd "$b";test ! -e FAILED;grep -Fxq "REFERENCE_EPOCH_VERIFIED $b" COMPLETE
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    done
    ;;
late)
    show tools/peak_z9_pair.sh >pair.sh
    bash pair.sh "$repo" "$base"
    [[ $3 == 1799446 ]]
    d=results/peak_force_vectors_1800742
    show "$d/vectors.npz" >vectors.npz
    show "$d/artifacts.sha256"|awk '$2=="vectors.npz"'|sha256sum --strict --status -c -
    prior=$base/analysis/peak_force_grid_$3
    (cd "$prior"
     grep -Fxq "FORCE_GRID_VERIFIED late" COMPLETE
     test ! -e FAILED
     cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_force_grid.sbatch")
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    for b in q l;do test "$b" -ef "$prior/$b";done
    cmp "$prior/artifacts.sha256" <(show results/peak_force_grid_1799446/artifacts.sha256)
    cp "$prior/summary.json" prior.json
    cp "$prior"/{matches.npz,shifts.csv} .
    cp "$prior/inputs.sha256" prev.sha256
    ;;
*) exit 2;;
esac
awk '$2~/^[ql]\// || $2~/\.py$/ && $2!="task.py"' prev.sha256 >parent.sha256
test "$(awk '$2~/^[ql]\// {n++}END{print n}' parent.sha256)" -eq 10
sha256sum --strict --status -c parent.sha256
if [[ $mode == early ]];then old=1800755;else old=1800756;fi
for name in bulk.npz summary.json;do
    dest=prior_bulk.npz
    if [[ $name == summary.json ]];then dest=original.json;fi
    show "results/peak_force_bulk_$old/$name" >"$dest"
    show "results/peak_force_bulk_$old/artifacts.sha256" | awk -v n="$name" -v t="$dest" '$2==n{print $1"  "t}' |sha256sum --strict --status -c -
done
sha256sum job.sbatch revision.txt plan.md policy.txt *.py original.json prior_bulk.npz shifts.csv parent.sha256 prior.json prev.sha256 matches.npz >inputs.sha256
if [[ $mode == late ]];then sha256sum vectors.npz >>inputs.sha256;fi
for b in q l;do
    sha256sum "$b"/{artifacts.sha256,summary.json,rank_0.log} "$b"/output_00001/{info_00001.txt,data_00001.h5} >>inputs.sha256
done
/home/kjhan/miniconda3/bin/python -sB task.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt plan.md policy.txt inputs.sha256 summary.json >artifacts.sha256
echo "FORCE_WAVES_VERIFIED $mode" >COMPLETE
