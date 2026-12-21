#!/bin/bash
#SBATCH --job-name=rar-z49-terms
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_terms_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_terms_%j.err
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
cmp "$0" <(show tools/peak_force_terms.sbatch)
out=$base/analysis/peak_force_terms_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_force_terms_plan_2026-12-21.md >plan.md
mode=${2:-early}
echo "Static $mode decomposition in the two parent boxes. No evolution, dumps or backups. 512 MiB allowance." >policy.txt
show tools/peak_force_terms.py >task.py
for name in peak_l13_matter lcdm_g434_trace_density lcdm_g434_music_replay peak_uniform_force peak_z9_gravity peak_z9_peaks peak_z9_flow lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show tools/$name.py >"$name.py"
done
for f in catalog.tsv pilot.tsv;do
    show results/peak_zoom_sites_1774962/$f >"$f"
    show results/peak_zoom_sites_1774962/artifacts.sha256|awk -v f="$f" '$2==f'|sha256sum --strict --status -c -
done
case "$mode" in
early)
    ln -s "$base/runs/peak_reference_epoch_1781089" q
    ln -s "$base/runs/peak_reference_epoch_1781202" l
    d=peak_z9_gravity_1797823
    show results/$d/inputs.sha256 |awk '$2~/^[ql]\//' >parent.sha256
    sha256sum --strict --status -c parent.sha256
    for b in q l;do
        (cd "$b";test ! -e FAILED;grep -Fxq "REFERENCE_EPOCH_VERIFIED $b" COMPLETE
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    done
    show results/$d/summary.json >prior.json
    show results/$d/artifacts.sha256|awk '$2=="summary.json"{print $1"  prior.json"}'|sha256sum --strict --status -c -
    ;;
late)
    show tools/peak_z9_pair.sh >pair.sh
    bash pair.sh "$repo" "$base"
    prior=$base/analysis/peak_z9_gravity_1798833
    (cd "$prior"
     grep -Fxq "Z9_GRAVITY_VERIFIED pair" COMPLETE
     test ! -e FAILED
     cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_z9_gravity.sbatch")
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    for b in q l;do test "$b" -ef "$prior/$b";done
    cp "$prior/summary.json" prior.json
    sha256sum pair.sh "$prior"/{revision.txt,artifacts.sha256,inputs.sha256} >parent.sha256
    ;;
*) exit 2;;
esac
sha256sum job.sbatch revision.txt plan.md policy.txt *.py *.tsv parent.sha256 prior.json >inputs.sha256
for b in q l;do
    sha256sum "$b"/{artifacts.sha256,summary.json,rank_0.log} "$b"/output_00001/{info_00001.txt,data_00001.h5} >>inputs.sha256
done
/home/kjhan/miniconda3/bin/python -sB task.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt plan.md policy.txt inputs.sha256 summary.json positions.tsv states.npz groups.csv examples.csv >artifacts.sha256
echo "FORCE_TERMS_VERIFIED $mode" >COMPLETE
