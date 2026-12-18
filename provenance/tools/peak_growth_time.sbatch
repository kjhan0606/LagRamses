#!/bin/bash
#SBATCH --job-name=rar-growth-time
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_growth_time_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_growth_time_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_growth_time.sbatch")
root=$base/analysis/peak_growth_time_$SLURM_JOB_ID
mkdir "$root";cd "$root"
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" archive "$rev" provenance/tools/{peak_growth_time,g434_matched_density,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar xf -
git -C "$repo" show "$rev:provenance/results/peak_parent_spectra_1776067/cross.csv" >cross.csv
ln -s "$base/runs/peak_parent_qepoch_minmod_1774530" coarse
ln -s "$base/runs/peak_parent_qepoch_minmod_fine_1776009" fine
sha256sum provenance/tools/*.py cross.csv > inputs.sha256
for d in coarse fine;do
    (cd "$d";grep -Fxq Q100_EPOCH_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum "$d"/{inputs.sha256,artifacts.sha256} >>inputs.sha256
done
cmp fine/ramses_final3d coarse/ramses_final3d
cmp fine/effective.nml <(sed 's/^ nstepmax=800$/ nstepmax=1600/' coarse/effective.nml)
for f in coarse/ic8/ic_*;do cmp "$f" "fine/ic8/${f##*/}";done
case "$2" in
    reference) ;;
    score|paired)
        bands=$base/analysis/peak_growth_bands_1779497
        (cd "$bands";grep -Fxq "GROWTH_BANDS_VERIFIED both" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
        cp "$bands"/{bands.csv,retry.json} .
        ln -s "$base/runs/peak_long_retry_1778502" long
        (cd long;grep -Fxq LONG_REPLAY_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
        cmp long/effective.nml coarse/effective.nml
        sha256sum bands.csv retry.json long/artifacts.sha256 >>inputs.sha256
        if [[ $2 == paired ]];then
            [[ $3 =~ ^[0-9]+$ ]]
            ln -s "$base/runs/peak_long_retry_$3" refined
            (cd refined;grep -Fxq LONG_FINE_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
            cmp refined/ramses_final3d long/ramses_final3d
            cmp refined/effective.nml fine/effective.nml
            for f in long/ic8/ic_*;do cmp "$f" "refined/ic8/${f##*/}";done
            cp refined/checks.json refined_retry.json
            sha256sum refined_retry.json refined/artifacts.sha256 >>inputs.sha256
        fi ;;
    *) exit 2 ;;
esac
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_growth_time.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 timing.csv >artifacts.sha256
if [[ $2 == score ]];then sha256sum retry.json >>artifacts.sha256;fi
if [[ $2 == paired ]];then sha256sum retry.json refined_retry.json paired.csv >>artifacts.sha256;fi
echo "GROWTH_TIME_VERIFIED $2" > COMPLETE
