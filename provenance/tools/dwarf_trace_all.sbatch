#!/bin/bash
#SBATCH --job-name=rar-dwarf-trace
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_trace_all_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_trace_all_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
n=${2:?grid}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_trace_all.sbatch")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
root=$base/analysis/dwarf_trace_all_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir products
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf 'One archived z=0 parent read. No dumps or backups. n=%s free_bytes=%s\n' "$n" "$free" > output_policy.txt
if [[ "$n" == 256 ]]; then
    catdir=$base/analysis/dwarf_catalog_1756883
    snap=$base/runs/lcdm_z0_parent_direct_1271100/output_00003/data_00003.h5
    mapping=$base/analysis/dmo_lagrangian_id_1269366/cell_xyz_by_id.npy
    cmp "$catdir/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/dwarf_catalog_1756883/artifacts.sha256")
    echo "c0de6ba260c2d693eaa60d765d6a285a8db9883669ac41afe8287c386ab77ae4  $mapping" > parents.sha256
else
    test "$n" == 512
    [[ ${3:?fine catalogue job} =~ ^[0-9]+$ ]]
    catdir=$base/analysis/dwarf_catalog_$3
    parent=$base/runs/dwarf_z0_1756863
    snap=$(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B -c 'import json,sys; m=json.load(open(sys.argv[1])); assert abs(m["aexp"]-1)<1e-8 and m["particle_count"]==512**3; print(m["snapshot"])' "$catdir/products/summary.json")
    mapping=$parent/ic/ic_particle_ids
    test -f "$(dirname "$snap")/COMPLETE"
    echo "d20c57735d36ddffd592c9de73692327046e21dfb9588b44d5773b84c5d8cba2  $mapping" > parents.sha256
    sha256sum "$parent/run.log" >> parents.sha256
fi
grep -Fxq "DWARF_CATALOG_${n}_VERIFIED" "$catdir/COMPLETE"
expected=99c5873c41d7d4aeebc1e9dc6d5d7efc555c57e5
if [[ $n == 512 ]]; then expected=$rev; fi
grep -Fxq "$expected" "$catdir/revision.txt"
(cd "$catdir";sha256sum -c --status artifacts.sha256 products/grouping.sha256)
awk -v path="$snap" '$2==path {print}' "$catdir/parents.sha256" >> parents.sha256
test "$(grep -Fc "  $snap" parents.sha256)" -eq 1
sha256sum "$catdir"/{artifacts.sha256,groups.tag,converted/id_by_row.npy,catalog.csv,products/{summary.json,shortlist.csv,candidate_m200c.csv}} >> parents.sha256
sha256sum -c --status parents.sha256
git -C "$repo" archive "$rev" provenance/tools/{dwarf_trace_all,rar_dwarf_rank,rar_dwarf_ids,lcdm_z0_candidate_lagrangian_trace,lcdm_z0_center_sensitivity}.py provenance/results/ddo47_trace_1756700/products provenance/results/ddo47_buffer_1756732/products/points_4.txt | tar -xf -
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/dwarf_trace_all.py "$n" "$snap" "$catdir" "$mapping" products > products/checks.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DWARF_TRACE_${n}_VERIFIED > COMPLETE
