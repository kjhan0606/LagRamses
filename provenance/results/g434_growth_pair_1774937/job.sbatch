#!/bin/bash
#SBATCH --job-name=rar-g434-3growth
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_growth_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_growth_pair_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_growth_pair.sbatch")

out=$base/analysis/g434_growth_pair_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap" qmask
ln -s "$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008/ic_refmap" lmask
echo 'f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37  qmask' > inputs.sha256
echo '7c6889848c3dce8ed3e2208479015e17644ccf2b23e99d09bdb05a88bafa84d8  lmask' >> inputs.sha256
git -C "$repo" show "$rev:provenance/results/g434_initial_transport_1774599/translations.tsv" > initial.tsv
args=()
mode=${2:-early}
case "$mode" in
    early)
        items=(1764616:00003 1765622:00004 1765503:00001 1766352:00002 1765207:L 1765633:L)
        git -C "$repo" show "$rev:provenance/results/g434_matched_late_pair_1765213/thermal.json" > thermal0.json
        git -C "$repo" show "$rev:provenance/results/g434_lcdm_qumond_z86_1765635_1765696/pair/thermal.json" > thermal1.json;;
    late)
        items=(1765622:00004 1765639:00005 1767665:epoch 1767882:fresh)
        for j in 0 1;do
            pair=(1767729 1767891)
            parent=$base/analysis/g434_fullphysics_pair_${pair[j]}
            (cd "$parent";test -s COMPLETE;sha256sum --strict --status -c artifacts.sha256)
            cp "$parent/thermal.json" "thermal$j.json"
        done;;
    *) exit 2;;
esac
for item in "${items[@]}";do
    id=${item%:*}
    num=${item#*:}
    if [[ $num == L ]];then
        dir=$base/runs/lcdm_g434_qumond_epoch_$id
        file=zoom/output_00001/data_00001.h5
    elif [[ $num == epoch || $num == fresh ]];then
        dir=$base/runs/lcdm_g434_fullphysics_${num}_$id
        file=output_00001/data_00001.h5
    else
        dir=$base/runs/qumond_g434_sources_$id
        file=output_$num/data_$num.h5
        (cd "$dir";sha256sum --strict --status -c checkpoint.sha256)
        grep -Fq "  $file" "$dir/checkpoint.sha256"
    fi
    (cd "$dir";test -s COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$dir/artifacts.sha256" >> inputs.sha256
    args+=("$dir/$file")
done
git -C "$repo" archive "$rev" -- provenance/tools/{g434_growth_pair,g434_matched_velocity,g434_initial_velocity,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum thermal?.json initial.tsv job.sbatch revision.txt provenance/tools/*.py >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_growth_pair.py "$mode" "${args[@]}" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json growth.tsv > artifacts.sha256
echo "GROWTH_VERIFIED $mode" > COMPLETE
