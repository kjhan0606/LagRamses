#!/bin/bash
#SBATCH --job-name=rar-long-sites
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_long_sites_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_long_sites_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_long_sites.sbatch")
label=peak_long_sites
if [[ ${3:-} == bands ]];then label=peak_growth_bands;fi
out=$base/analysis/${label}_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{peak_long_sites,peak_uniform_force,peak_growth_projection,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
if [[ $label == peak_growth_bands ]];then
    git -C "$repo" show "$rev:provenance/tools/peak_growth_bands.py" > provenance/tools/peak_growth_bands.py
fi
echo "$2" > mode.txt
model=q
ids=(1774530 retry)
case "$2" in
    plus) ;;
    reversed_q) ids=(flip_1776096 minuslong_1777188);;
    reversed_n) model=n; ids=(flip_1776097 minuslong_1778488);;
    both_n) model=n; ids=(1774584 long_1778487 flip_1776097 minuslong_1778488);;
    both) ids+=(flip_1776096 minuslong_1777188);;
    *) exit 2;;
esac
roots=()
sha256sum job.sbatch revision.txt mode.txt provenance/tools/*.py tests/*.py > inputs.sha256
git -C "$repo" show "$rev:provenance/tools/peak_long_input.sh" > verify.sh
source verify.sh
sha256sum verify.sh >> inputs.sha256
for id in "${ids[@]}"; do
    d=$base/runs/peak_parent_${model}epoch_minmod_$id
    if [[ $id == retry ]];then d=$base/runs/peak_long_retry_1778502;fi
    roots+=("$d")
    verify_long_input "$d" "${roots[0]}" "${model^^}100_EPOCH_VERIFIED"
    cmp "${roots[0]}/effective.nml" "$d/effective.nml"
    grep -Fxq " use_mond=.$([[ $model == q ]] && echo true || echo false)." "$d/effective.nml"
    if [[ $model == n ]];then
        case "$id" in
            1774584) refid=1774530 ;;
            long_1778487) refid=long_1777187 ;;
            flip_1776097) refid=flip_1776096 ;;
            minuslong_1778488) refid=minuslong_1777188 ;;
            *) exit 2 ;;
        esac
        ref=$base/runs/peak_parent_qepoch_minmod_$refid
        cmp "$ref/ramses_final3d" "$d/ramses_final3d"
        cmp "$ref/effective.nml" <(sed 's/^ use_mond=.false.$/ use_mond=.true./' "$d/effective.nml")
        for f in "$ref"/ic8/ic_*;do cmp "$f" "$d/ic8/${f##*/}";done
        sha256sum "$ref"/{effective.nml,ramses_final3d,ic8/ic_*} >> inputs.sha256
    fi

    sha256sum "$d"/{inputs.sha256,artifacts.sha256,summary.json} >> inputs.sha256
done
for pair in peak_parent_sites_1773452/sites.npz:sites.npz peak_epoch_tidal_1776017/pilot.tsv:pilot.tsv peak_parent_ltime_1776066/samples.npz:reference.npz;do
    git -C "$repo" show "$rev:provenance/results/${pair%:*}" > "${pair#*:}"
done
if [[ $2 == both_n ]]; then
    refdir=$base/analysis/peak_long_sites_1778534
    (cd "$refdir"; grep -Fxq "LONG_SITES_VERIFIED reversed_n" COMPLETE;sha256sum -c --strict --status artifacts.sha256)
    cp "$refdir/samples.npz" reference.npz
fi
sha256sum sites.npz pilot.tsv reference.npz >> inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_long_sites.py "$2" "${roots[@]}"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt mode.txt pilot.csv response.csv samples.npz > artifacts.sha256
if [[ $2 == plus || $2 == both ]];then sha256sum retry.json >> artifacts.sha256;fi
if [[ $label == peak_growth_bands ]];then
    env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_growth_bands.py "$2" "${roots[@]}"
    sha256sum --strict --status -c inputs.sha256 artifacts.sha256
    sha256sum bands.csv >> artifacts.sha256
    echo "GROWTH_BANDS_VERIFIED $2" > COMPLETE
else
    echo "LONG_SITES_VERIFIED $2" > COMPLETE
fi
