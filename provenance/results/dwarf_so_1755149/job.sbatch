#!/bin/bash
#SBATCH --job-name=rar-dwarf-so
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_so_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_so_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_so.sbatch")
root=$base/analysis/dwarf_so_${SLURM_JOB_ID:?}
hop=$base/analysis/hop_lcdm_z0_1271118
snap=$base/runs/lcdm_z0_parent_direct_1271100/output_00003/data_00003.h5
old=$base/analysis/lcdm_z0_so_m200_1271672/candidate_m200c.csv
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir products
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo "Read existing 256 cubed DMO parent, no new snapshots or backups. free_bytes=$free" > output_policy.txt
cat > parents.sha256 <<EOF
c29a0672bc1999f8f339eedb9497c205d648c2d1a60ac90b6f1d1bf3614a766e  $snap
c1ec7d1b42feb93eb90851c56d534554551d912f11cafb676e775b09fc2540b8  $hop/catalog.csv
1b773e14c999490f22fba616c0edc98475469da8994d633a26b28526883c2525  $hop/converted/id_by_row.npy
25c6dfe702c4aa5b4452946336eeba2d00adb01129ed08f0015a4e0ba1aeebbd  $hop/groups.tag
581c4ef7d1f247fca1192a3472711d66dba34bdea37b91471bf16092244e050b  $old
EOF
sha256sum -c --status parents.sha256
git -C "$repo" archive "$rev" provenance/tools/rar_dwarf_{so,rank}.py provenance/results/ddo133_parent_screen_1755010/products/scenarios.csv provenance/results/rar_zoom_mass_selection_20261203/photometric_mass_budget.csv | tar -xf -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
srun -n1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/rar_dwarf_so.py "$snap" "$hop/catalog.csv" "$hop/groups.tag" "$hop/converted/id_by_row.npy" products
"$py" -B provenance/tools/rar_dwarf_rank.py products "$old" > products/regression.txt
sha256sum revision.txt job.sbatch output_policy.txt parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DWARF_SO_COMPLETE > COMPLETE
