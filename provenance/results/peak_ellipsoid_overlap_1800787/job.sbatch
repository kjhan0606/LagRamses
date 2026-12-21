#!/bin/bash
#SBATCH --job-name=rar-ellipsoid-overlap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ellipsoid_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ellipsoid_overlap_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
simulation_rev=$2
[[ $rev =~ ^[0-9a-f]{40}$ && $simulation_rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_ellipsoid_overlap.sbatch)
out=$base/analysis/peak_ellipsoid_overlap_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Read pre-hydro force samples. No simulation, snapshots or backups. 256 MiB allowance." >policy.txt
show tools/peak_ellipsoid_pair.py >pair.py
show tools/peak_ellipsoid_overlap.py >task.py
show tools/peak_ellipsoid_sample.py >sample.py
for f in lcdm_g434_trace_density lcdm_g434_displaced;do show tools/$f.py >"$f.py";done
show peak_ellipsoid_force_2026-12-21.md >plan.md
show results/peak_tier_source_1800306/source.csv >source.csv
ln -s "$base/analysis/peak_ellipsoid_pair_1800603" sphere
ln -s "$base/analysis/peak_ellipsoid_shift_1800635" shift
grep -Fxq INITIAL_FORCE_PAIR_VERIFIED sphere/COMPLETE
grep -Fxq 'TIER_SHIFT_MEASURED ellipsoid' shift/COMPLETE
for p in sphere shift;do
    (cd "$p";test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp "$p/artifacts.sha256" <(show "results/$(basename "$(realpath "$p")")/artifacts.sha256")
done
cmp pair.py sphere/task.py
cmp sample.py sphere/sample.py
cp shift/summary.json shift.json
echo "$simulation_rev" >simulation_revision.txt
sha256sum job.sbatch revision.txt policy.txt plan.md simulation_revision.txt *.py source.csv shift.json sphere/artifacts.sha256 shift/artifacts.sha256 >inputs.sha256
shift 2
[[ $# == 6 ]]
for b in l q n;do
    root=$1
    id=$2
    shift 2
    [[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_${b}_[A-Za-z0-9]+$ && $id =~ ^[0-9]+$ ]]
    ln -s "$root" "$b"
    grep -Fxq "$id" "$b/jobid.txt"
    grep -Fxq "$simulation_rev" "$b/revision.txt"
    grep -Fxq "TIER_STEP_VERIFIED $b" "$b/COMPLETE"
    test ! -e "$b/FAILED"
    cmp "$b/coverage.json" <(show results/peak_ellipsoid_check_1800633/summary.json)
    cmp "$b/runner.sh" <(show tools/peak_tier_first.sh)
    cmp "$b/job.sbatch" <(show tools/peak_tier_first_$b.sbatch)
    cmp sample.py "$b/sample.py"
    cmp "$b/effective.nml" "sphere/$b/effective.nml"
    cmp "$b/ramses_final3d" "sphere/$b/ramses_final3d"
    for run in "$b" "sphere/$b";do
        (cd "$run";sha256sum --strict --status -c artifacts.sha256 logs.sha256)
        sha256sum "$run"/{artifacts,logs}.sha256 "$run"/ic13/ic_refmap "$run"/ic14/ic_deltab >>inputs.sha256
    done
done
cmp q/ramses_final3d n/ramses_final3d
sed 's/^ use_mond=\.true\.$/ use_mond=.false./' q/effective.nml |cmp n/effective.nml -
for item in ic{8..14} ssp;do test q/"$item" -ef n/"$item";done
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt plan.md policy.txt inputs.sha256 summary.json shift.json >artifacts.sha256
echo INITIAL_FORCE_OVERLAP_VERIFIED >COMPLETE
