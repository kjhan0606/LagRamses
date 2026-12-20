#!/bin/bash
#SBATCH --job-name=rar-p2-fireqgas
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fireqgas_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fireqgas_%j.err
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
cmp "$0" <(show tools/rar_p2_fireqgas.sbatch)
out=$base/rar_p2_fireqgas_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 8589934592
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE m11q 20 kpc aperture from four public snapshot chunks. No observed spectra or velocity maps. No new simulation snapshots or backups. 3 GiB output limit.' >policy.txt
src=results/rar_fire_qmass_1795685
for name in host.json metadata.json enclosed.npz remote.py probe.py ranges.tsv;do show "$src/$name" >"$name";done
show "$src/artifacts.sha256" >source.sha256
for name in host.json metadata.json enclosed.npz remote.py probe.py ranges.tsv;do
    grep -E "  ${name}$" source.sha256 |sha256sum --strict --status -c -
done
show fire_m11q_kinematics_plan_2026-12-21.md >plan.md
show tools/rar_p2_fireqgas.py >task.py
sha256sum *.py *.npz *.json ranges.tsv plan.md source.sha256 revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_Q_APERTURE_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt ledger.tsv aperture.json m11q_native.npz plan.md >artifacts.sha256
echo FIRE_Q_APERTURE_VERIFIED >COMPLETE
