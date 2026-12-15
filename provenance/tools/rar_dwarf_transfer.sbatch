#!/bin/bash
#SBATCH --job-name=rar-dwarf-tf13
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_transfer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_transfer_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_transfer.sbatch")
root=$base/analysis/dwarf_transfer_${SLURM_JOB_ID:?}
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir products
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo "Linear GR transfer tables only, no IC grids, snapshots or backups. free_bytes=$free" > output_policy.txt
cat > parents.sha256 <<EOF
2382c3c8a00d8302f06e23db2b108f3218bfd8d8dda2fb61c4d355621e0c3e8f  $base/initial_conditions/lcdm_photometric_l12_inputs_1578517/200/transfer_z49.dat
fe6282a9c192146ce1dcea1fe8f682c5b1b325b0eacf27ceccc8e509242cb6b3  $base/initial_conditions/lcdm_g434_enclosing_z99_1746560/200/transfer_z99.dat
EOF
sha256sum -c --status parents.sha256
cp "$base/initial_conditions/lcdm_photometric_l12_inputs_1578517/200/transfer_z49.dat" reference_z49.dat
cp "$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/200/transfer_z99.dat" reference_z99.dat
git -C "$repo" show "$rev:provenance/tools/rar_dwarf_transfer.py" > transfer.py
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=2
srun -n1 -c2 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B transfer.py
sha256sum revision.txt job.sbatch output_policy.txt parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DWARF_TRANSFER_COMPLETE > COMPLETE
