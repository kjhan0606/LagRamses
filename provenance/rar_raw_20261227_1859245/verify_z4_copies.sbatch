#!/bin/bash
#SBATCH --job-name=rar-raw-z4check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_raw_z4check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_raw_z4check_%j.err
# Read-only test for byte-identical input copies. No new simulations or dumps.
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
work=$base/audits/rar_raw_z4check_${SLURM_JOB_ID:?}
mkdir "$work"
cp "$0" "$work/job.sbatch"
cd "$base"
expect=549446a755096df73811af385c4483359e39874287aea23f1fcc75161816318b
meta=6c0064c0cf093dfd56435b80dd9d7d13d0978920bcb2188e2432cefcb104773e
for dir in runs/dmo_rz4_1269416/continuous runs/dmo_rz4_1269416/restart \
           runs/dmo_rz4_capacity_1269531 runs/dmo_z1_explore_1269548; do
    data=$dir/output_00001/data_00001.h5
    info=$dir/output_00001/info_00001.txt
    test -f "$data"
    test "$(realpath "$data")" = "$base/$data"
    test "$(stat -c %s:%h:%u "$data")" = "3096889384:1:$(id -u)"
    grep -Fxq 00001 "$dir/output_00001/COMPLETE"
    stat -c '%n %i %s %b %y %z' "$data" >>"$work/before.txt"
    printf '%s  %s\n' "$expect" "$data" "$meta" "$info" >>"$work/storage.sha256"
done
sha256sum --strict -c "$work/storage.sha256"
for file in runs/dmo_rz4_1269416/{continuous,restart}/output_00001/data_00001.h5 \
            runs/{dmo_rz4_capacity_1269531,dmo_z1_explore_1269548}/output_00001/data_00001.h5; do
    stat -c '%n %i %s %b %y %z' "$file" >>"$work/after.txt"
done
cd "$work"
cmp before.txt after.txt
sha256sum job.sbatch before.txt after.txt storage.sha256 >artifacts.sha256
echo RAR_Z4_COPIES_VERIFIED >COMPLETE
