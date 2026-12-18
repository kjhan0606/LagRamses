#!/bin/bash
#SBATCH --job-name=rar-dwarf-cat
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_catalog_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_catalog_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
old=$base/analysis/hop_lcdm_z0_1271118
rev=${1:?revision}
n=${2:?resolution}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_catalog.sbatch")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 34359738368
root=$base/analysis/dwarf_catalog_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir products
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf 'One z=0 snapshot read, zero new dumps or backups. n=%s free_bytes=%s\n' "$n" "$free" > output_policy.txt
cat > parents.sha256 <<END
f6944816008940e7b5e3e161dfa3b33961043dd9989b6e91736cd549d45296c7  $old/catalog_z0.py
46b28898333ba1259ea1795494aab65159086fccf9a388cd48d6ee8cabc17ac2  $old/convert.py
d867bf6fb870d244bdf8571fb6a3f6c346f675288119db93d01a2b4ea216c6ee  $old/hop
3ac7508156e0f3d050e108849f3f5fdc46d3a4ca3b9dfaa282a0abbef0c1bc0c  $old/regroup
END
if [[ "$n" == 256 ]]; then
    snap=$base/runs/lcdm_z0_parent_direct_1271100/output_00003/data_00003.h5
    git -C "$repo" show "$rev:provenance/results/lcdm_photometric_zoom_1578501/parent_inputs.sha256" | grep -E 'data_00003.h5|groups.tag|id_by_row.npy|catalog.csv' >> parents.sha256
else
    test "$n" == 512
    # The first native output is a high-redshift checkpoint.
    resume=${3:?verified 24-rank continuation job}
    [[ "$resume" =~ ^[0-9]+$ ]]
    parent=$base/runs/dwarf_z0_resume_$resume
    grep -Fxq DWARF_Z0_RESUME_VERIFIED "$parent/COMPLETE"
    if [[ "$resume" == 1779513 ]]; then
        grep -Fxq "$base/runs/dwarf_z0_resume_1774170" "$parent/parent_path.txt"
        grep -Fxq "$base/runs/dwarf_z0_1756863" "$parent/initial_parent_path.txt"
        grep -Fxq "$base/runs/dwarf_z0_1756863" "$base/runs/dwarf_z0_resume_1774170/parent_path.txt"
    else
        grep -Fxq "$base/runs/dwarf_z0_1756863" "$parent/parent_path.txt"
    fi
    grep -Fxq 785c69b3dacf8dfc654ee87bf89b815a370eb603 "$parent/physics_revisions.txt"
    snap=$(cat "$parent/final_snapshot_path.txt")
    [[ "$snap" =~ ^$parent/output_([0-9]{5})/data_([0-9]{5}).h5$ ]]
    test "${BASH_REMATCH[1]}" = "${BASH_REMATCH[2]}"
    test ! -L "$(dirname "$snap")"
    test -f "$(dirname "$snap")/COMPLETE"
    git -C "$repo" show "$rev:provenance/tools/dwarf_snapshot_manifest.py" > verify_snapshot.py
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB verify_snapshot.py "$parent" "$snap" > snapshot_verification.json
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B - "$parent/final.json" <<'ENDPOINT'
import json,sys
data=json.load(open(sys.argv[1]))
assert abs(data["aexp"]-1)<1e-8 and data["ncpu"]==24 and data["particles"]==512**3
ENDPOINT
    (cd "$parent";sha256sum -c --status artifacts.sha256 inputs.sha256)
    sha256sum "$snap" "$parent/run.log" "$parent/ic/ic_particle_ids" verify_snapshot.py snapshot_verification.json >> parents.sha256
fi
sha256sum -c --status parents.sha256
git -C "$repo" archive "$rev" provenance/tools/{dwarf_catalog,rar_dwarf_rank,rar_dwarf_so,lcdm_z0_candidate_lagrangian_trace,test_rar_dwarf_rank}.py provenance/results/{ddo133_parent_screen_1755010,ddo47_parent_1756650,dwarf_so_1755149}/products provenance/results/rar_zoom_mass_selection_20261203/photometric_mass_budget.csv | tar -xf -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
run_py(){ srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B "$@"; }
run_py provenance/tools/test_rar_dwarf_rank.py > products/synthetic.txt
run_py "$old/convert.py" "$snap" converted > conversion.log
if [[ "$n" == 256 ]]; then
    cmp converted/id_by_row.npy "$old/converted/id_by_row.npy"
    cmp converted/simple.dat "$old/converted/simple.dat"
    cp "$old/groups.tag" .
else
    srun -n1 "$old/hop" -in converted/simple.dat -p 1.0 -o density > hop.log 2>&1
    srun -n1 "$old/regroup" -root density -douter 80.0 -dsaddle 200.0 -dpeak 240.0 -f77 -o groups > regroup.log 2>&1
fi
run_py "$old/catalog_z0.py" "$snap" groups.tag converted/id_by_row.npy . > catalog.log
if [[ "$n" == 256 ]]; then cmp catalog.csv "$old/catalog.csv"; fi
run_py provenance/tools/rar_dwarf_so.py "$snap" catalog.csv groups.tag converted/id_by_row.npy products
run_py provenance/tools/dwarf_catalog.py "$n" > products/checks.txt
sha256sum -c --status parents.sha256
sha256sum catalog.csv catalog_summary.json groups.tag converted/id_by_row.npy converted/conversion.json > products/grouping.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DWARF_CATALOG_${n}_VERIFIED > COMPLETE
