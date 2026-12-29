#!/bin/bash
#SBATCH --job-name=rar-iv-frozen
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:15:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_frozen_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_frozen_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_frozen.sbatch)
out=$base/analysis/iv_frozen_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "201 periodic QUMOND fields for the fixed weak disc. No gas evolution, snapshots or backups." >policy.txt
for f in iv_frozen iv_ramp iv_account iv_budget iv_layer iv_live g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
    show "tools/$f.py" >"$f.py"
done
for pair in weak:1895067 slow:1895066 fast:1895065; do
    src=$base/runs/iv_ramp_${pair#*:}
    grep -Fxq IV_RAMP_VERIFIED_20myr "$src/COMPLETE"
    cmp "$src/artifacts.sha256" <(show "results/iv_ramp_${pair#*:}/artifacts.sha256")
    (cd "$src"; test ! -e FAILED; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum "$src/artifacts.sha256" >>parents.sha256
    cp "$src/calls.csv" "${pair%:*}.csv"
    if [[ $pair == weak:* ]]; then
        ln -s "$src"/{ic,seed.json,star_profile_code.dat} .
    else
        for f in ic/ic_d seed.json star_profile_code.dat; do cmp "$src/$f" "$f"; done
    fi
done
show results/iv_layer_1894901/layer.csv >layer.csv
show results/iv_history_1895094/profiles.csv >profiles.csv
sha256sum job.sbatch *.txt *.py parents.sha256 *.csv seed.json ic/ic_d star_profile_code.dat >inputs.sha256
module purge
unset LD_LIBRARY_PATH PYTHONHOME PYTHONPATH PYTHONOPTIMIZE
export IV_DISC_MESH=128 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB iv_frozen.py
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch policy.txt revision.txt parents.sha256 inputs.sha256 fields.csv impulses.csv summary.json >artifacts.sha256
echo IV_FROZEN_VERIFIED >COMPLETE
