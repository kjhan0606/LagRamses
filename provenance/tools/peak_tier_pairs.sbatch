#!/bin/bash
#SBATCH --job-name=rar-t14-pairs
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_pairs_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_pairs_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_tier_pairs.sbatch)
out=$base/analysis/peak_tier_pairs_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_tier_2026-12-21.md >plan.md
echo "Check gas, CDM and terminal mask at matched resolution. No snapshots or backups." >policy.txt
show tools/peak_tier_pairs.py >task.py
show tools/lcdm_g434_trace_density.py >lcdm_g434_trace_density.py
ln -s "$base/initial_conditions/peak_tier_fields_1800054" tier
cmp tier/artifacts.sha256 <(show results/peak_tier_fields_1800054/artifacts.sha256)
cmp tier/coverage.json <(show results/peak_tier_check_1800032/summary.json)
(cd tier; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 fields.sha256)
ln -s "$base/initial_conditions/peak_tier_cut_1800105" cut
cmp cut/artifacts.sha256 <(show results/peak_tier_cut_1800105/artifacts.sha256)
(cd cut;test ! -e FAILED;grep -Fxq TIER_MATCHED_L11 COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cmp cut/q/registration.json cut/l/registration.json
(cd cut; sha256sum {q,l}/ic*/ic_* {q,l}/registration.json l/matched.json) >fields.sha256
sha256sum job.sbatch revision.txt policy.txt plan.md *.py cut/artifacts.sha256 tier/{artifacts,fields}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
(cd cut;sha256sum --strict --status -c "$out/fields.sha256")
sha256sum job.sbatch revision.txt policy.txt plan.md inputs.sha256 summary.json fields.sha256 >artifacts.sha256
echo TIER_PAIRS_VERIFIED >COMPLETE
