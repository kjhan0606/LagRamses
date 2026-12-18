#!/bin/bash
#SBATCH --job-name=rar-flip-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_flip_response_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_flip_response_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_flip_response.sbatch")
out=$base/analysis/peak_flip_response_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{peak_flip_response,peak_uniform_force,peak_growth_projection,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
[[ $2 == final || $2 == forecast || $2 == harmonics || $2 == evolved ]]
echo "$2" > mode.txt
roots=()
sha256sum job.sbatch revision.txt mode.txt provenance/tools/*.py tests/*.py > inputs.sha256
pairs=(q:1774530 q:flip_1776096 n:1774584 n:flip_1776097)
if [[ $2 == evolved ]];then
    [[ $3 =~ ^[0-9]+$ && $4 =~ ^[0-9]+$ ]]
    if [[ $3 == 1778502 ]];then
        git -C "$repo" show "$rev:provenance/tools/peak_long_input.sh" > verify.sh
        source verify.sh
        sha256sum verify.sh >> inputs.sha256
        pairs+=("q:retry" "q:minuslong_$4")
        if [[ $# == 6 ]];then
            [[ $5 == 1778487 && $6 == 1778488 ]]
            pairs+=("n:long_$5" "n:minuslong_$6")
        else
            [[ $# == 4 ]]
        fi
    else
        pairs+=("q:long_$3" "q:minuslong_$4")
    fi
fi
for pair in "${pairs[@]}";do
    m=${pair%:*}
    d=$base/runs/peak_parent_${m}epoch_minmod_${pair#*:}
    if [[ $pair == q:retry ]];then d=$base/runs/peak_long_retry_1778502;fi
    roots+=("$d")
    (cd "$d";sha256sum --strict --status -c inputs.sha256)
    if [[ $pair == q:retry ]];then
        verify_long_input "$d" "${roots[0]}" Q100_EPOCH_VERIFIED
    else
        cmp "${roots[0]}/ramses_final3d" "$d/ramses_final3d"
    fi
    cmp "${roots[0]}/effective.nml" <(sed 's/^ use_mond=.false.$/ use_mond=.true./' "$d/effective.nml")
    grep -Fxq " use_mond=.$([[ $m == q ]] && echo true || echo false)." "$d/effective.nml"
    sha256sum "$d"/{inputs.sha256,ic8/ic_*} >> inputs.sha256
    if [[ $2 != forecast || $pair == q:1774530 ]];then
        if [[ $pair != q:retry ]];then
            (cd "$d";grep -Fxq "${m^^}100_EPOCH_VERIFIED" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
        fi
        sha256sum "$d"/{artifacts.sha256,summary.json,output_00001/data_00001.h5} >> inputs.sha256
    fi
done
if [[ ${#roots[@]} == 8 ]];then
    for i in 4 5;do
        for f in "${roots[i]}"/ic8/ic_*;do cmp "$f" "${roots[i+2]}/ic8/${f##*/}";done
    done
fi
for i in 0 1;do
    for f in "${roots[i]}"/ic8/ic_*;do cmp "$f" "${roots[i+2]}/ic8/${f##*/}";done
done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_flip_response.py "${roots[@]:0:4}" "$2" "${roots[@]:4}" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum summary.json inputs.sha256 mode.txt job.sbatch revision.txt > artifacts.sha256
if [[ -f retry.json ]];then sha256sum retry.json >> artifacts.sha256;fi
echo "FLIP_${2^^}_VERIFIED" > COMPLETE
