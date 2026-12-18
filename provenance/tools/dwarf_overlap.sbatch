#!/bin/bash
#SBATCH --job-name=rar-dwarf-links
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_overlap_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?revision}
mode=${2:?replay or cross}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_overlap.sbatch")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/dwarf_overlap_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir products
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf 'Read archived halo labels and indices only. No dumps or backups. mode=%s free_bytes=%s\n' "$mode" "$free" > output_policy.txt
old=$base/dwarf_catalog_1756883
mapping=$base/dmo_lagrangian_id_1269366/cell_xyz_by_id.npy
echo "c0de6ba260c2d693eaa60d765d6a285a8db9883669ac41afe8287c386ab77ae4  $mapping" > parents.sha256
cmp "$old/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/dwarf_catalog_1756883/artifacts.sha256")
check_catalog(){
    grep -Fxq "DWARF_CATALOG_${2}_VERIFIED" "$1/COMPLETE"
    local expected=99c5873c41d7d4aeebc1e9dc6d5d7efc555c57e5
    if [[ $2 == 512 ]]; then expected=$rev; fi
    grep -Fxq "$expected" "$1/revision.txt"
    (cd "$1";sha256sum -c --status artifacts.sha256 products/grouping.sha256)
    sha256sum "$1"/{artifacts.sha256,groups.tag,converted/id_by_row.npy,products/{summary.json,shortlist.csv,candidate_m200c.csv}} >> parents.sha256
}
check_catalog "$old" 256
if [[ "$mode" == replay ]]; then
    new=$old
else
    test "$mode" == cross
    [[ ${3:?fine catalogue job} =~ ^[0-9]+$ ]]
    new=$base/dwarf_catalog_$3
    check_catalog "$new" 512
fi
sha256sum -c --status parents.sha256
git -C "$repo" archive "$rev" provenance/tools/{dwarf_overlap,rar_dwarf_rank,rar_dwarf_ids,lcdm_z0_candidate_lagrangian_trace}.py | tar -xf -
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/dwarf_overlap.py "$old" "$new" "$mapping" products > products/checks.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DWARF_OVERLAP_${mode}_VERIFIED > COMPLETE
