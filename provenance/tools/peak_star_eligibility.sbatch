#!/bin/bash
#SBATCH --job-name=rar-star-cuts
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_star_eligibility_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_star_eligibility_%j.err
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_star_eligibility_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_star_eligibility.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
echo "$2" > mode.txt
case "$2" in
pilot)
    ln -s "$base/runs/peak_dual_series_1776625" q
    ln -s "$base/runs/peak_zoom_lepoch_1776871" l
    grep -Fxq DUAL_SERIES_VERIFIED q/COMPLETE
    grep -Fxq LCDM_ZOOM_EARLY_VERIFIED l/COMPLETE
    git -C "$repo" show "$1:provenance/results/peak_birth_overlap_1777368/summary.json" > overlap.json ;;
calibrated)
    ln -s "$base/runs/peak_dual_series_1782177" q
    ln -s "$base/runs/peak_zoom_lepoch_1782345" l
    grep -Fxq REFERENCE_SERIES_VERIFIED q/COMPLETE
    grep -Fxq LCDM_REFERENCE_EARLY_VERIFIED l/COMPLETE ;;
*) exit 2 ;;
esac
for p in peak_star_eligibility lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
for b in q l;do
    (cd "$b";sha256sum --strict --status -c artifacts.sha256)
    realpath "$b" >> sources.txt
done
(cd q;sha256sum --strict --status -c full.sha256)
for file in patch/lagRamses/star_formation.kjhan.f90 amr/constants.f90 amr/units.f90;do
    cmp <(git -C "$repo" show "458ee76b:$file") <(git -C "$repo" show "7d29fe97:$file")
done
for r in 458ee76b 7d29fe97;do
    git -C "$repo" show "$r:patch/lagRamses/sink_particle.kjhan.f90" | sed -n '/^subroutine kjhan_make_sink(/,/^end subroutine kjhan_make_sink/p' > "$r.sink"
    test -s "$r.sink"
done
cmp 458ee76b.sink 7d29fe97.sink
sha256sum *.py *.sink sources.txt {q,l}/{artifacts.sha256,effective.nml,output_00001/info_00001.txt} > inputs.sha256
if [[ $2 == pilot ]];then sha256sum overlap.json >> inputs.sha256;fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB peak_star_eligibility.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 sources.txt job.sbatch revision.txt mode.txt summary.json > artifacts.sha256
echo "STAR_CUTS_VERIFIED $2" > COMPLETE
