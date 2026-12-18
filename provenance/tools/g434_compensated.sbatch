#!/bin/bash
#SBATCH --job-name=rar-g434-comp
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_compensated_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_compensated_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_compensated.sbatch")

out=$base/analysis/g434_compensated_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap" mask
echo 'f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37  mask' > inputs.sha256
git -C "$repo" show "$rev:provenance/results/g434_growth_pair_1774920/growth.tsv" > direct.tsv
git -C "$repo" show "$rev:provenance/results/g434_initial_transport_1774599/translations.tsv" > later.tsv
case "$2" in
    early) items=(1764616:00003 1765622:00004 1765503:00001 1766352:00002);;
    early_uniform)
        items=(1764616:00003 1765622:00004)
        prior=provenance/results/g434_compensated_1775815
        git -C "$repo" show "$rev:$prior/summary.json" > force_pair.json
        git -C "$repo" show "$rev:$prior/scales.csv" > force_pair.csv
        sha256sum force_pair.json force_pair.csv >> inputs.sha256;;
    early_lcdm)
        items=(1764616:00003 1765622:00004 1765207:L 1765633:L)
        ln -s "$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008/ic_refmap" lmask
        echo '7c6889848c3dce8ed3e2208479015e17644ccf2b23e99d09bdb05a88bafa84d8  lmask' >> inputs.sha256;;
    late) items=(1765622:00004 1765639:00005 1766352:00002 1774968:00003);;
    *) exit 2;;
esac
args=()
summaries=()
for item in "${items[@]}";do
    dir=$base/runs/qumond_g434_sources_${item%:*}
    num=${item#*:}
    if [[ $num == L ]];then
        dir=$base/runs/lcdm_g434_qumond_epoch_${item%:*}
        file=zoom/output_00001/data_00001.h5
        (cd "$dir";test -s COMPLETE;grep -Fq "  $file" artifacts.sha256
         sha256sum --strict --status -c artifacts.sha256)
        sha256sum "$dir/artifacts.sha256" >> inputs.sha256
        args+=("$dir/$file")
        continue
    fi
    file=output_$num/data_$num.h5
    (cd "$dir";test -s COMPLETE;grep -Fq "  $file" checkpoint.sha256
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    sha256sum "$dir"/{artifacts.sha256,checkpoint.sha256,summary.json} >> inputs.sha256
    args+=("$dir/$file")
    summaries+=("$dir/summary.json")
done
if [[ $2 == early_uniform ]];then
    [[ $3 =~ ^[0-9]+$ ]]
    uniform=$base/runs/g434_uniform_pair_$3
    (cd "$uniform";grep -Fxq G434_UNIFORM_PAIR_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    sha256sum "$uniform"/{artifacts.sha256,inputs.sha256} >> inputs.sha256
    for id in 1764616 1765622;do
        zoom=$base/runs/qumond_g434_sources_$id
        for field in ramses_final3d ic8/ic_{deltab,velbx,velby,velbz,pvar_00001,pvar_00002,pvar_00003};do
            cmp "$zoom/$field" "$uniform/$field"
        done
    done
    cp "$uniform/summary.json" gravity.json
    args+=("$uniform/output_00001/data_00001.h5" "$uniform/output_00002/data_00002.h5")
fi
git -C "$repo" archive "$rev" -- provenance/tools/{g434_compensated,g434_windows,qumond_g434_sources,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py | tar -xf -
sha256sum direct.tsv later.tsv job.sbatch revision.txt provenance/tools/*.py tests/*.py >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python=(env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$PWD/tests" /home/kjhan/miniconda3/bin/python -sB)
if [[ $2 == early_lcdm ]];then
    echo '{"comparison":"different matter content, expansion and ICs"}' > gravity.json
elif [[ $2 != early_uniform ]];then
    "${python[@]}" provenance/tools/qumond_g434_sources.py compare-gravity "${summaries[3]}" "${summaries[1]}" > gravity.json
fi
"${python[@]}" provenance/tools/g434_compensated.py "$2" "${args[@]}" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json scales.csv gravity.json > artifacts.sha256
echo "G434_COMPENSATED_VERIFIED $2" > COMPLETE
