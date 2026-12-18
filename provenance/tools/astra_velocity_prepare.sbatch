#!/bin/bash
#SBATCH --job-name=rar-vel-prepare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_velocity_prepare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_velocity_prepare_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_velocity_prepare.sbatch")
root=$base/analysis/astra_velocity_prepare_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'echo "Failure at $LINENO" >&2' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 8589934592
echo 'No evolution or dumps. 21 velocity files only, estimated 1.2 GiB, budget 4 GiB with 8 GiB free.' >policy.txt
echo "$rev" > revision.txt
cp "$0" job.sbatch
for name in astra_velocity_swap lcdm_g205_spatial_refinement_z49;do
 git -C "$repo" show "$rev:provenance/tools/$name.py" >"$name.py"
done
q=$base/runs/peak_dual_series_1782177
p=$base/runs/peak_dual_series_1776625
i=$base/initial_conditions/peak_reference_zoom_1781057
(cd "$q";echo '0ae81fe43381a5531d1337ee0d836f9979a4dabeb1ce17f1ca8dbb4c30c37ba7  inputs.sha256'|sha256sum --status -c -
 sha256sum --status --strict -c inputs.sha256)
(cd "$p";grep -Fxq DUAL_SERIES_VERIFIED COMPLETE
 echo '4e72298f42b6b16530ab4e64b05b2e3869229d339ae991bebec4470beeec2e7d  full.sha256'|sha256sum --status -c -
 sha256sum --strict --status -c full.sha256)
(cd "$i";grep -Fxq PAIRED_REFERENCE_L14_VERIFIED COMPLETE
 echo '9520f9be4a5fe9e03e7165482ec135294c1df98a477bf2d61fec3f4715c199a2  products.sha256'|sha256sum --status -c -
 grep -E '  l/ics/level_0(0[89]|1[0-4])/ic_(velb[xyz]|refmap)$' products.sha256 >"$root/donor.sha256"
 test "$(wc -l <"$root/donor.sha256")" = 28
 sha256sum --strict --status -c "$root/donor.sha256")
(cd "$base/analysis/peak_velocity_swap_1782392";grep -Fxq VELOCITY_SWAP_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 fields.sha256)
sha256sum job.sbatch revision.txt policy.txt *.py donor.sha256 "$i"/{products.sha256,summary.json} "$q"/inputs.sha256 "$p"/full.sha256 >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB astra_velocity_swap.py >swap.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 4294967296
sha256sum ic*/ic_* >fields.sha256
sha256sum fields.sha256 inputs.sha256 swap.json >artifacts.sha256
echo MATCHED_VELOCITY_SWAP_READY >COMPLETE
