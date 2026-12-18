#!/bin/bash
#SBATCH --job-name=rar-gas-window
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_gas_window_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_gas_window_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_gas_window_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_gas_window.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_gas_window.py" > compare.py
sha256sum compare.py > inputs.sha256
case $2 in
    early)
        ln -s "$base/analysis/peak_fixed_pc_1778776" early
        cmp early/artifacts.sha256 <(git -C "$repo" show "$1:provenance/results/peak_fixed_pc_1778776/artifacts.sha256")
        ln -s "$base/analysis/peak_fixed_ratio_1778806" ratio
        cmp ratio/artifacts.sha256 <(git -C "$repo" show "$1:provenance/results/peak_fixed_ratio_1778806/artifacts.sha256")
        ln -s "$base/runs/peak_cut13_series_1778154" n13
        ln -s "$base/runs/peak_dual_newton_1777551" n14
        ln -s "$base/runs/peak_cut13_series_1778153" q13
        ln -s "$base/runs/peak_dual_series_1776625" q14
        dirs=(early) ;;
    segment)
        ln -s "$base/analysis/peak_fixed_pc_1778797" q
        ln -s "$base/analysis/peak_fixed_pc_1778801" n
        ln -s "$base/analysis/peak_fixed_ratio_1778808" ratio
        ln -s "$base/runs/peak_cut13_series_1778798" n13
        ln -s "$base/runs/peak_dual_newton_1778799" n14
        ln -s "$base/runs/peak_cut13_series_1778781" q13
        ln -s "$base/runs/peak_dual_segment_1777535" q14
        dirs=(q n) ;;
    *) exit 2 ;;
esac
(cd ratio;grep -Fxq "FIXED_RATIO_VERIFIED $2" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
sha256sum ratio/{artifacts.sha256,summary.json} >> inputs.sha256
for d in "${dirs[@]}";do
    grep -F "  $d/vectors.npz" ratio/inputs.sha256 | sha256sum --strict --status -c -
    (cd "$d";grep -Fxq FIXED_PC_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$d"/{artifacts.sha256,vectors.npz,summary.json} >> inputs.sha256
done
for p in peak_aperture peak_force_kernel lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
    sha256sum "$p.py" >> inputs.sha256
done
for d in n13 n14 q13 q14;do
    src=${d:0:1}
    if [[ $2 == early ]];then src=early;fi
    grep -F "  $d/full.sha256" "$src/inputs.sha256" | sha256sum --strict --status -c -
    (cd "$d";sha256sum --strict --status -c artifacts.sha256 full.sha256)
    sha256sum "$d/full.sha256" >> inputs.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u PYTHONPATH -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB compare.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json direct.npz > artifacts.sha256
echo "GAS_WINDOW_VERIFIED $2" > COMPLETE
