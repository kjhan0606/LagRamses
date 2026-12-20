#!/bin/bash
#SBATCH --job-name=rar-p2-fireqfield
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fireqfield_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fireqfield_%j.err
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
cmp "$0" <(show tools/rar_p2_fireqfield.sbatch)
out=$base/rar_p2_fireqfield_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Native FIRE apertures. Ring selection and diagnostics. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
ref=$base/rar_fire_fieldcheck_1797011
cmp "$ref"/artifacts.sha256 <(show results/rar_fire_fieldcheck_1797011/artifacts.sha256)
(cd "$ref";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$ref"/{native.py,reference.py,stencil.py} .
show tools/rar_fire_nativeview.py >projection.py
show tools/rar_fire_regularity.py | sed '/^catalog, rings =/,$d' >regular.py
show results/rar_fire_matched_1797114/rings.csv >pilot.csv
show fire_m11q_kinematics_plan_2026-12-21.md >plan.md
case "$2" in
    m11b)
        src=$base/rar_fire_expand_1797057
        cmp "$src/artifacts.sha256" <(show results/rar_fire_expand_1797057/artifacts.sha256)
        grep -Fxq NATIVE_APERTURES_VERIFIED "$src/COMPLETE"
        ;;
    m11q)
        src=$base/rar_p2_fireqgas_1797183
        cmp "$src/task.py" <(show tools/rar_p2_fireqgas.py)
        cmp "$src/job.sbatch" <(show tools/rar_p2_fireqgas.sbatch)
        cmp "$src/plan.md" plan.md
        grep -Fxq FIRE_Q_APERTURE_VERIFIED "$src/COMPLETE"
        test "$(<"$src/revision.txt")" = f569746d3e59d2e3edd1114d53619f660b2755e6
        pilot=$base/rar_p2_fireqfield_$3
        grep -Fxq M11B_REPRODUCED "$pilot/COMPLETE"
        (cd "$pilot";sha256sum --strict --status -c artifacts.sha256)
        cmp "$pilot/task.py" <(show tools/rar_p2_fireqfield.py)
        ;;
    *) exit 2 ;;
esac
(cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
ln -s "$src/${2}_native.npz" .
echo "$2" >host.txt
show tools/rar_p2_fireqfield.py >task.py
sha256sum *.py *.npz *.csv host.txt plan.md revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
marker=FIRE_Q_COMPARISON_VERIFIED
if [[ "$2" == "m11b" ]];then marker=M11B_REPRODUCED;fi
grep -Fxq "$marker" progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt host.txt plan.md fields.csv checks.csv choices.csv velocity.csv scores.csv differences.csv summary.json >artifacts.sha256
echo "$marker" >COMPLETE
