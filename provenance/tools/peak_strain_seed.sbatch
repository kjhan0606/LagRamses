#!/bin/bash
#SBATCH --job-name=rar-strain-seed
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=18G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_strain_seed_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_strain_seed_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_strain_seed.sbatch")
out=$base/analysis/peak_strain_seed_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_strain_seed peak_zoom_strain peak_cut13_compare peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
sha256sum *.py > inputs.sha256
seed=$base/initial_conditions/peak_pilot_l14_1775743
pair=$base/analysis/peak_zoom_strain_1780850
(cd "$pair";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$seed";grep -E '  [ql]/ics/level_01[34]/ic_velb[xyz]$' products.sha256) > seed.sha256
test "$(wc -l < seed.sha256)" = 12
(cd "$seed";sha256sum --strict --status -c "$out/seed.sha256")
for key in q13 q14 l13 l14;do
    ln -s "$(realpath "$pair/$key")" "$key"
    model=${key:0:1}
    lev=${key:1}
    for axis in x y z;do
        test "$(realpath "$key/ic$lev/ic_velb$axis")" = "$(realpath "$seed/$model/ics/level_0$lev/ic_velb$axis")"
    done
    manifest=full.sha256
    if [[ $model == l ]];then manifest=artifacts.sha256;fi
    (cd "$key";grep -E '  output_00001/data_00001.h5$' "$manifest" | sha256sum --strict --status -c -)
    sha256sum "$key/$manifest" >> inputs.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_strain_seed.py > table.csv
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 seed.sha256 revision.txt job.sbatch table.csv > artifacts.sha256
echo SEED_STRAIN_VERIFIED > COMPLETE
