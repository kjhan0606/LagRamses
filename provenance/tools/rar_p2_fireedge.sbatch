#!/bin/bash
#SBATCH --job-name=rar-p2-fireedge
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fireedge_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fireedge_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_p2_fireedge.sbatch)
out=$base/rar_p2_fireedge_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Native FIRE apertures. Ring selection and diagnostics. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
show results/rar_fire_extended_1797098/extended.csv >core.csv
show results/rar_fire_compare_1797080/force_checks.csv >core_checks.csv
for h in m11q m11v m11c;do
    case $h in
        m11c) src=rar_fire_mhdfield_1797369_1 ;;
        m11q) src=rar_p2_fireqfield_1797205 ;;
        m11v) src=rar_fire_mhdfield_1797369_2 ;;
    esac
    show results/$src/fields.csv >"$h.csv"
    show results/$src/checks.csv >"${h}_checks.csv"
done
for f in radii pairs counts bounds dispersion residuals matched;do
    show results/rar_p2_firepopulation_1797459/$f.csv >"$f.csv"
done
show results/rar_fire_expand_1797057/m11b_summary.json >m11b.json
show results/rar_fire_expand_1797055/m11h_summary.json >m11h.json
show results/rar_fire_expand_1797056/m11d_summary.json >m11d.json
for h in m11i m11e;do show results/rar_fire_native_1796999/${h}_summary.json >"$h.json";done
show results/rar_p2_fireqgas_1797183/aperture.json >m11q.json
show results/rar_fire_mhdgas_1797358_1/audit.json >m11c.json
show results/rar_fire_mhdgas_1797358_2/audit.json >m11v.json
show results/rar_fire_compare_1797080/comparisons.csv >oldviews.csv
show results/rar_p2_fireqfield_1797205/velocity.csv >m11q_views.csv
show results/rar_fire_mhdfield_1797369_1/velocity.csv >m11c_views.csv
show results/rar_fire_mhdfield_1797369_2/velocity.csv >m11v_views.csv
show tools/rar_p2_firehalo.py | sed '/^# Positive decreasing/,$d' >halo.py
show results/rar_p2_fireanchor_1797482/constraints.csv >constraints.csv
show results/rar_p2_fireanchor_1797482/holdout.csv >holdout.csv
show results/rar_p2_fireanchor_1797482/regular.csv >regular.csv
show results/rar_p2_firepopulation_1797459/offsets.csv >offsets.csv
for h in m11b m11c m11d m11e m11h m11i m11q m11v;do
    file=${h}_native.npz
    case "$h" in
        m11b) id=rar_fire_expand_1797057 ;;
        m11c) id=rar_fire_mhdgas_1797358_1;file=native.npz ;;
        m11v) id=rar_fire_mhdgas_1797358_2;file=native.npz ;;
        m11d) id=rar_fire_expand_1797056 ;;
        m11h) id=rar_fire_expand_1797055 ;;
        m11e|m11i) id=rar_fire_native_1796999 ;;
        m11q) id=rar_p2_fireqgas_1797183 ;;
    esac
    cmp "$base/$id/artifacts.sha256" <(show results/$id/artifacts.sha256)
    (cd "$base/$id";grep -F "  $file" artifacts.sha256 |sha256sum --strict --status -c -)
    ln -s "$base/$id/$file" "$h.npz"
done
export MPLCONFIGDIR="$out/mpl"
show tools/rar_p2_fireedge.py >task.py
sha256sum *.py *.csv *.json *.npz revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq OUTER_MASS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt halo.py mass.csv minimum.csv overview.csv matched_summary.csv halos.png halos.pdf >artifacts.sha256
echo OUTER_MASS_VERIFIED >COMPLETE
