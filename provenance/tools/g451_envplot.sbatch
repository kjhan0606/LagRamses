#!/bin/bash
#SBATCH --job-name=rar-g451-envplot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_envplot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_envplot_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_envplot.sbatch)
src=$base/analysis/g451_env_1894990
grep -Fxq G451_ENV_VERIFIED "$src/COMPLETE"
test ! -e "$src/FAILED"
cmp "$src/job.sbatch" <(show tools/g451_env.sbatch)
(cd "$src"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256 sources.sha256)
out=$base/analysis/g451_envplot_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Use only recorded accelerations and verified G451 metadata. No new simulation or dumps." >policy.txt
cp "$src"/{fields.csv,paired.csv,checks.json,snapshots.txt} .
cp "$src/artifacts.sha256" parent.sha256
for tool in g451_envplot zoom_paired_ages ramses_snapshot_units; do show tools/$tool.py >"$tool.py"; done
while read -r stage l q; do
    for m in l q; do
        p=${!m}
        if [[ $p == q_only && $stage == step621 ]]; then continue; fi
        dir=$(dirname "$(dirname "$p")")
        name=${p#"$dir"/}
        name=${name/data_/info_}
        name=${name%.h5}.txt
        (cd "$dir"; grep -F "  $name" checkpoint.sha256 | sha256sum --strict --status -c -)
        cp "$dir/$name" "${stage}_$m.txt"
    done
done <snapshots.txt
sha256sum *.py *.txt job.sbatch parent.sha256 *.csv checks.json >inputs.sha256
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
mkdir "$MPLCONFIGDIR"
/home/kjhan/miniconda3/bin/python -sB g451_envplot.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt parent.sha256 inputs.sha256 environment.pdf environment.png ranks.csv history.csv >artifacts.sha256
echo G451_ENVPLOT_VERIFIED >COMPLETE
