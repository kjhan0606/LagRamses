#!/bin/bash
#SBATCH --job-name=rar-1672-cont
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_continuous_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_continuous_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
out=$base/ngc1672_continuous_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ngc1672_continuous.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
echo "$2" > mode.txt
for p in ngc1672_continuous ngc2403_external_halo ngc2403_cpu512_radial_holdout;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
git -C "$repo" show "$1:provenance/results/mhongoose_ngc1672_outer_1766068/light.json" > light.json
git -C "$repo" show "$1:provenance/results/mhongoose_dr3_screen_inputs/targets.csv" > targets.csv
case "$2" in
    pilot)
        for pair in phangs_geometry:1775503 hi_geometry:1775501 infrared_geometry:1775522;do
            g=${pair%:*}
            mkdir "$g"
            git -C "$repo" show "$1:provenance/results/ngc1672_outer_summary_1775523/${pair#*:}/forces.csv" > "$g/forces_384_192.csv"
        done ;;
    full)
        src=$base/ngc1672_grid_check_1777329
        (cd "$src";grep -Fxq NGC1672_GRID_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
        for g in phangs_geometry hi_geometry infrared_geometry;do
            mkdir "$g";cp "$src/$g"/forces_*.csv "$g/"
        done ;;
    *) exit 2 ;;
esac
sha256sum *.py light.json targets.csv *_geometry/*.csv > inputs.sha256
export MPLCONFIGDIR="$out/cache" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB ngc1672_continuous.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt mode.txt inputs.sha256 bounds.csv summary.json > artifacts.sha256
echo NGC1672_CONTINUOUS_VERIFIED > COMPLETE
