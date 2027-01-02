#!/bin/bash
#SBATCH --job-name=rar-g451-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_pair_update_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_pair_update_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONHOME PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
stage=${2:?extend for replay, step621, step621_q, z39, z29, z24, z19, z14, z9, z7, z4, z3, z2, z1 or z0}
mid=
pqnum=
models=(l q)
paths=()
verified=G451_PAIR_VERIFIED
if [[ $stage == step621_q ]]; then
    stage=step621
    models=(q)
    paths=(q_only)
    verified=G451_SINGLE_Q_VERIFIED
fi
[[ "$rev" =~ ^[a-f0-9]{40}$ ]]
case "$stage" in
    extend) marker=EXTENDED; l=1804770; q=1804769; num=00003 ;;
    step621) marker=STEP621; l=1804836; q=1804835; num=00004 ;;
    z39)
        [[ $# -ge 3 && $# -le 6 ]]
        if [[ $# -ge 5 ]]; then [[ $5 =~ ^[1-9][0-9]*$ ]]; fi
        if [[ $# == 6 ]]; then [[ $6 =~ ^[1-9][0-9]*$ && $6 != 1804895 ]]; fi
        marker=Z39; l=${6:-1804895}; q=${5:-1907888}; num=00005 ;;
    z29)
        # z29 Z39_PAIR_JOB Z39_PAIR_REV LCDM_JOB QUMOND_JOB [QUMOND_Z34_JOB]
        [[ $# == 6 || $# == 7 ]] || exit 2
        marker=Z29; l=$5; q=$6; num=00006; mid=${7:-}
        [[ $l =~ ^[0-9]+$ && $q =~ ^[0-9]+$ && $l != "$q" ]] || exit 2
        if [[ $# == 7 ]]; then [[ $mid =~ ^[0-9]+$ && $mid != "$q" && $mid != "$l" ]] || exit 2; fi ;;
    z24|z19|z14|z9|z7|z4|z3|z2|z1|z0)
        # stage PRIOR_PAIR PRIOR_REV L Q PRIOR_L PRIOR_Q PRIOR_Q_OUTPUT_NUMBER
        [[ $# == 9 ]] || exit 2
        case $stage in
            z24) pair_previous=z29; prior_number=6 ;;
            z19) pair_previous=z24; prior_number=7 ;;
            z14) pair_previous=z19; prior_number=8 ;;
            z9)  pair_previous=z14; prior_number=9 ;;
            z7)  pair_previous=z9; prior_number=10 ;;
            z4)  pair_previous=z7; prior_number=11 ;;
            z3)  pair_previous=z4; prior_number=12 ;;
            z2)  pair_previous=z3; prior_number=13 ;;
            z1)  pair_previous=z2; prior_number=14 ;;
            z0)  pair_previous=z1; prior_number=15 ;;
        esac
        marker=${stage^^}
        printf -v pair_number '%05d' "$prior_number"
        printf -v num '%05d' "$((prior_number+1))"
        [[ $9 == "$pair_number" || $9 == "$num" ]] || exit 2
        for id in "$3" "$5" "$6" "$7" "$8";do [[ $id =~ ^[1-9][0-9]*$ ]] || exit 2;done
        [[ $(printf '%s\n' "$3" "$5" "$6" "$7" "$8"|sort -u|wc -l) == 5 ]] || exit 2
        l=$5; q=$6; prev_l=$7; prev_q=$8; pqnum=$9 ;;
    *) exit 2 ;;
esac
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_pair_update.sbatch)
out=$base/analysis/g451_pair_update_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_pair_update g451_region_history g451_centre_rings g451_gas_report \
    g451_population g451_live_header peak_qpp_p3_epoch \
    g451_expansion g451_sf_coverage g451_box_expansion \
    g451_birth_conditions g451_rank_epoch g451_writer g451_remap_restart g451_radial_flow g451_pair_eta g451_thermal g451_energy_audit zoom_checkpoint_outlook \
    rar_zoom_ring_forces rar_zoom_gas_rotation ngc2403_radial_contrast \
    zoom_inner_spin zoom_tag_spin zoom_paired_ages ramses_snapshot_units \
    lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density; do
    show "tools/$f.py" >"$f.py"
done
stage_site_file(){
    local parent=$1 name=$2 dest=${3:-$2}
    show "results/$parent/$name" >"$dest"
    show "results/$parent/artifacts.sha256" | awk -v f="$name" -v dest="$dest" '$2==f{print $1 "  " dest}' |
        sha256sum --strict --status -c -
}
stage_site_file g434_parent_peak_registration_1766875 registration.json
stage_site_file qumond_peak_l13_ic_1768731 registration.json shifts.json
stage_site_file g451_trace_ic_models_1802002 report.json seed.json
stage_site_file g451_sf_coverage_1884299 coverage.json
stage_site_file g451_expansion_1884603 expansion.json
stage_site_file g451_box_expansion_1885302 census.json
for f in check_grafic_zoom_reader.py check_qumond_cosmo_step.py; do
    git -C "$repo" show "$rev:tests/$f" >"$f"
done
# Only the compact parent selection is needed at a new epoch.
prior=g451_region_history_1860287
show "results/$prior/artifacts.sha256" >selection.sha256
show "results/$prior/parent_cells.csv.gz" >parent_cells.csv.gz
grep -F '  parent_cells.csv.gz' selection.sha256 | sha256sum --strict --status -c -
for f in origins.csv.gz membership.csv history.csv; do
    cp "$base/analysis/$prior/$f" .
    grep -F "  $f" selection.sha256 | sha256sum --strict --status -c -
done
# A dependent job can start before the fourth pair has been archived in Git.
# Tie the compact mass table to both restart manifests used to reach z=39.
verify_restart_parent(){
    local child=$1 parent=$2 branch=$3 epoch=$4 manifest=inputs.sha256 checkpoint line
    (cd "$child"
     grep -Fxq "$(sha256sum inputs.sha256)" artifacts.sha256
     # The recovered 64-rank writer sealed a separate list of its inputs.
     # Check both links in the chain and the actual checkpoint destination.
     if [[ $branch == q && $epoch == z39 && -f parents.sha256 ]]; then
         grep -Fxq "$(sha256sum parents.sha256)" inputs.sha256
         grep -Fxq "$(sha256sum parents.sha256)" artifacts.sha256
         sha256sum --strict --status -c parents.sha256
         [[ $(realpath -e output_00004/data_00004.h5) == "$parent/output_00004/data_00004.h5" ]]
         manifest=parents.sha256
     fi
     for checkpoint in checkpoint.sha256 artifacts.sha256; do
         line=$(sha256sum "$parent/$checkpoint")
         grep -Fxq "$line" "$manifest"
     done)
}
stage_live_pair(){
    local src=$base/analysis/$1 pin=$2 m parent child checkpoint line
    [[ $pin =~ ^[0-9a-f]{40}$ ]]
    local previous=step621 number=00004 pl=1804836 pq=1804835
    if [[ $stage == z29 ]]; then
        previous=z39; number=00005
        # Either verified predecessor can have been written by a replacement.
        local tag left right extra l_prefix=$base/runs/g451_z39_l_ q_prefix=$base/runs/g451_z39_q_
        read -r tag left right extra <"$src/snapshots.txt"
        [[ $tag == z39 && -z $extra && $left == "$l_prefix"*/output_00005/data_00005.h5 &&
           $right == "$q_prefix"*/output_00005/data_00005.h5 ]]
        pl=${left#"$l_prefix"}; pl=${pl%%/*}
        pq=${right#"$q_prefix"}; pq=${pq%%/*}
        [[ $pl =~ ^[1-9][0-9]*$ && $pq =~ ^[1-9][0-9]*$ && $pl != "$pq" ]]
    fi
    if [[ -n $pqnum ]];then previous=$pair_previous; number=$pair_number; pl=$prev_l; pq=$prev_q; fi
    local qnumber=${pqnum:-$number}
    grep -Fxq "G451_PAIR_VERIFIED $previous" "$src/COMPLETE"
    (cd "$src"
     for file in job.sbatch revision.txt snapshots.txt sources.sha256 sample.csv.gz; do
         grep -Fxq "$(sha256sum "$file")" artifacts.sha256
     done
     sha256sum --strict --status -c artifacts.sha256)
    grep -Fxq "$pin" "$src/revision.txt"
    cmp "$src/job.sbatch" <(git -C "$repo" show "$pin:provenance/tools/g451_pair_update.sbatch")
    local lp=$base/runs/g451_${previous}_l_$pl qp=$base/runs/g451_${previous}_q_$pq
    grep -Fxq "$previous $lp/output_$number/data_$number.h5 $qp/output_$qnumber/data_$qnumber.h5" "$src/snapshots.txt"
    for m in l q; do
        parent=$lp
        if [[ $m == q ]]; then parent=$qp; fi
        child=$base/runs/g451_${stage}_${m}_${!m}
        (cd "$child"; grep -Fxq "$(sha256sum inputs.sha256)" artifacts.sha256)
        if [[ $m == q && -n $mid ]]; then
            local bridge=$base/runs/g451_z34_q_$mid
            (cd "$bridge"
             grep -Fxq 'G451_Z34_VERIFIED q' COMPLETE
             grep -Fxq "$(sha256sum inputs.sha256)" artifacts.sha256
             sha256sum --strict --status -c artifacts.sha256)
            for checkpoint in checkpoint.sha256 artifacts.sha256; do
                grep -Fxq "$(sha256sum "$bridge/$checkpoint")" "$child/inputs.sha256"
            done
            sha256sum "$bridge"/{COMPLETE,artifacts.sha256,inputs.sha256,checkpoint.sha256,summary.json} >>sources.sha256
            child=$bridge
        fi
        for checkpoint in checkpoint.sha256 artifacts.sha256; do
            line=$(sha256sum "$parent/$checkpoint")
            grep -Fxq "$line" "$src/sources.sha256"
        done
        verify_restart_parent "$child" "$parent" "$m" "$stage"
    done
    cp "$src/artifacts.sha256" preceding.sha256
    cp "$src/sample.csv.gz" preceding.csv.gz
    sha256sum "$src"/{COMPLETE,artifacts.sha256,revision.txt,snapshots.txt,sources.sha256} >>sources.sha256
}
if [[ $stage == z39 || $stage == z29 || -n $pqnum ]]; then
    [[ $3 =~ ^[0-9]+$ ]]
    prev=g451_pair_update_$3
    if [[ $# -ge 4 || $stage != z39 ]]; then
        stage_live_pair "$prev" "$4"
    else
        [[ $# == 3 ]]
        show "results/$prev/COMPLETE" | grep -Fxq 'G451_PAIR_VERIFIED step621'
        show "results/$prev/artifacts.sha256" >preceding.sha256
        show "results/$prev/sample.csv.gz" >preceding.csv.gz
    fi
    grep -F '  sample.csv.gz' preceding.sha256 | sed 's/  sample.csv.gz$/  preceding.csv.gz/' |
        sha256sum --strict --status -c -
    echo "$prev" >preceding.txt
    more=(preceding.txt preceding.sha256)
else
    audit=g451_energy_audit_1871985
    show "results/$audit/artifacts.sha256" >audit.sha256
    for f in paired.json ledger.json; do
        show "results/$audit/$f" >"$f"
        grep -F "  $f" audit.sha256 | sha256sum --strict --status -c -
    done
    more=(audit.sha256)
fi
if [[ $stage == extend ]]; then
    for file in "$prior"/region_history g451_centre_rings_1860326/centre_rings \
        g451_radial_flow_1860365/spheres g451_birth_conditions_1860574/conditions; do
        show "results/$file.json" >"${file##*/}.json"
    done
fi
for m in "${models[@]}"; do
    dir=$base/runs/g451_${stage}_${m}_${!m}
    grep -Fxq "G451_${marker}_VERIFIED $m" "$dir/COMPLETE"
    if [[ $stage == z39 && $m == l && $l != 1804895 ]]; then
        /home/kjhan/miniconda3/bin/python -sB - "$dir/policy.json" <<'PY'
import json
import sys
with open(sys.argv[1]) as stream:
    policy = json.load(stream)
assert policy['hydro_transport'] == 'llf_sonic_minmod'
PY
    fi
    if [[ $m == q && -n $mid ]]; then num=00007; fi
    if [[ -n $pqnum && $m == q ]];then
        num=$(printf '%05d' "$((10#$pqnum+1))")
    fi
    if [[ $stage == z24 && $m == q && -f $dir/bridge.sha256 ]]; then
        [[ $pqnum == 00006 && $prev_q == 1913546 ]]
        (cd "$dir"
         grep -Fxq "$(sha256sum bridge.sha256)" inputs.sha256
         sha256sum --strict --status -c bridge.sha256)
        /home/kjhan/miniconda3/bin/python -sB - "$dir" <<'PY'
from pathlib import Path
import json, sys
from g451_rank_epoch import verify_output
run = Path(sys.argv[1])
assert json.loads((run/'policy.json').read_text())['route'] == 'q24step1055'
assert verify_output(run, 'q') == run/'output_00008/data_00008.h5'
PY
        num=00008
    fi
    path=$dir/output_$num/data_$num.h5
    test -f "$path" && test ! -L "$path" || exit 1
    if [[ $stage =~ ^z(19|14|9|7|4|3|2|1|0)$ || -e $dir/population.json ]];then
        (cd "$dir";grep -Fxq "$(sha256sum population.json)" artifacts.sha256)
        sha256sum "$dir/population.json" >>sources.sha256
    fi
    (cd "$dir"
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
     grep -E '  (effective\.nml|ramses_final3d)$' inputs.sha256 | sha256sum --strict --status -c -
     grep -F '  rank_0.log' logs.sha256 | sha256sum --strict --status -c -)
    sha256sum "$dir"/{COMPLETE,summary.json,artifacts.sha256,checkpoint.sha256,logs.sha256,rank_0.log} \
        "$dir"/{inputs.sha256,ramses_final3d,effective.nml} "$dir/output_$num/info_$num.txt" >>sources.sha256
    paths+=("$path")
done
printf '%s %s %s\n' "$stage" "${paths[@]}" >snapshots.txt
shopt -s nullglob
sha256sum *.py *.json *.csv *.csv.gz job.sbatch revision.txt snapshots.txt \
    sources.sha256 selection.sha256 "${more[@]}" >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_pair_update.py
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt snapshots.txt inputs.sha256 sources.sha256 \
    report.json measurements.json sample.csv.gz >artifacts.sha256
echo "$verified $stage" >COMPLETE
