#!/bin/bash
#SBATCH --job-name=rar-ddo-edgescore
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_edge_score_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_edge_score_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo154_edge_score.sbatch)
out=$base/analysis/ddo154_edge_score_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
echo 'Compare frozen DDO 154 models with the published Iorio table. No snapshots or backups. 512 MiB allowance.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/ddo154_edge_score.py >task.py
d=ddo154_fire_radius_1799036
for f in halo.csv recovered.csv;do
    show results/$d/$f >"$f"
    show results/$d/artifacts.sha256 |awk -v f="$f" '$2==f'|sha256sum --strict --status -c -
done
show results/ddo154_observed_1778230/iorio.txt >iorio.txt
show results/ddo154_fire_obs_1799011/inputs.sha256 |grep '  iorio.txt$' |sha256sum --strict --status -c -
show results/ddo154_fire_obs_1799011/scores.csv >scores.csv
show results/ddo154_fire_obs_1799011/artifacts.sha256 |grep '  scores.csv$' |sha256sum --strict --status -c -
src=$base/analysis/ddo154_edge_1799028
grep -Fxq 5e810ce118c0bac821ec9d4a3e62f392008b8cd4 "$src/revision.txt"
grep -Fxq DDO154_EDGE_VERIFIED "$src/COMPLETE"
(cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$src"/fields.csv .
cp "$src"/artifacts.sha256 parent.sha256
grep '  fields.csv$' parent.sha256|sha256sum --strict --status -c -
sha256sum revision.txt job.sbatch policy.txt task.py *.csv iorio.txt parent.sha256 >inputs.sha256
export MPLCONFIGDIR="$out/mpl"
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt summary.json metrics.csv residuals.csv sensitivity.pdf sensitivity.png >artifacts.sha256
echo DDO154_EDGE_SCORE_VERIFIED >COMPLETE
