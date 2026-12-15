#!/bin/bash
#SBATCH --job-name=rar-dwarf-ids
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_ids_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_ids_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions/dmo_parent_z49_n512_1754998
rev=${1:?Full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_ids.sbatch")
grep -Fxq DWARF_PARENT_IC_VERIFIED "$ic/COMPLETE"
cmp "$ic/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/dwarf_parent_ic_1754998/artifacts.sha256")
(cd "$ic"; sha256sum -c --status artifacts.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 10737418240
root=$base/initial_conditions/dwarf_ids_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir ic
ln -s "$ic"/ics/level_009/ic_* ic/
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/rar_dwarf_ids.py" > make_ids.py
echo "GRAFIC identity file 1073745976 bytes, no dumps or backups, free_bytes=$free" > output_policy.txt
sha256sum "$ic/artifacts.sha256" > parents.sha256
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B make_ids.py ic > audit.json
sha256sum job.sbatch revision.txt make_ids.py output_policy.txt parents.sha256 audit.json ic/ic_particle_ids > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DWARF_IDS_VERIFIED > COMPLETE
