#!/bin/bash
#SBATCH --job-name=rar-g451-first
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_first_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_first_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
model=$2
target=${3:-g451}
case "$target" in
 g451) stage_job=${4:-1801722} ;;
 g434|g470|g1059|g487|g503) stage_job=${4:?paired reader input job} ;;
 *) exit 2 ;;
esac
[[ $stage_job =~ ^[0-9]+$ ]]
phase=${5:-first}
write_checkpoint=false
fixed_epoch=false
case "$phase" in
 epoch) write_checkpoint=true ;;
 common_epoch|l13_epoch) write_checkpoint=true; fixed_epoch=true ;;
 first) ;;
 force_ref|newton) test "$model" = q ;;
 *) exit 2 ;;
esac
staged=$base/initial_conditions/${target}_reader_inputs_$stage_job
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_first_step.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
case "$model" in
 l) donor=$base/runs/peak_qpp_p3_epoch_l_1793175; ranks=8; mem=32768; nml=lcdm.nml; exe=7aadcfd06a9c0c3928763db5bfb29e25ab0ff6dd71f44849476b85be247e2104 ;;
 q) donor=$base/runs/peak_qpp_p3_epoch_q_1793174; ranks=16; mem=20480; nml=qumond.nml; exe=4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9 ;;
 *) exit 2;;
esac
py=/home/kjhan/miniconda3/bin/python
clean_py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE "$py" -sB "$@"; }
(cd "$staged"; grep -Fxq "${target^^}_PAIRED_READER_INPUTS_VERIFIED" COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256
 grep "^.*  $model/ic" views.sha256|sha256sum --strict --status -c -
 cmp "$nml" "$model/effective.nml")
read -r finest rank_gib < <(clean_py - "$staged/capacity.json" "$model" <<'PYCODE'
import json
import sys
from pathlib import Path

capacity = json.loads(Path(sys.argv[1]).read_text())
low, high = capacity["initial_ic_levels"]
assert low == 8 and high in (12, 13)
rank_gib = capacity.get("fixed_capacity_recovery", {}).get("rank_gib", {}).get(sys.argv[2], 0)
assert isinstance(rank_gib, int) and 0 <= rank_gib <= 31
print(high, rank_gib)
PYCODE
)
if [[ $finest == 13 ]]; then
    [[ $target == g451 && ( $phase == first || $phase == l13_epoch ) ]]
    if [[ $model == l ]]; then
        ranks=32
        mem=16384
    else
        ranks=64
        mem=24576
    fi
    if (( rank_gib > 0 )); then mem=$((1024 * rank_gib)); fi
else
    [[ $phase != l13_epoch ]]
fi
if [[ $finest == 13 && -z ${SLURM_MEM_PER_CPU:-} ]]; then
    # Also accept the previously verified per-node L13 layout.
    ranks_per_node=16
    test "$SLURM_NTASKS_PER_NODE" = "$ranks_per_node"
    test "$SLURM_MEM_PER_NODE" = "$((ranks_per_node * mem))"
    ((SLURM_JOB_NUM_NODES * ranks_per_node >= ranks))
else
    test "$SLURM_MEM_PER_CPU" = "$mem"
fi
test "$SLURM_NTASKS" = "$ranks"
(cd "$donor"; grep -Fxq "QPP_P3_EPOCH_VERIFIED $model" COMPLETE; grep '  ssp/' inputs.sha256|sha256sum --strict --status -c -)
reader=$donor/ramses_final3d
use_refmap=false
use_initial_balance=false
build_inputs=()
if [[ $fixed_epoch == true ]]; then
    # The first-step jobs deliberately did not write checkpoints.
    [[ $# == 7 && $6 =~ ^[1-9][0-9]*$ && $6 != "$7" ]]
    pair_jobs=("l:$6")
    if [[ $7 == 0 ]]; then
        [[ $phase == l13_epoch && $model == l ]]
    else
        [[ $7 =~ ^[1-9][0-9]*$ ]]
        pair_jobs+=("q:$7")
    fi
    for pair in "${pair_jobs[@]}"; do
        member=${pair%:*}
        first=$base/runs/${target}_first_${member}_${pair#*:}
        (cd "$first"
         test ! -e FAILED
         grep -Fxq "${target^^}_INITIAL_STEP_VERIFIED $member" COMPLETE
         read -r first_rev < revision.txt
         [[ $first_rev =~ ^[a-f0-9]{40}$ ]]
         cmp job.sbatch <(git -C "$repo" show "$first_rev:provenance/tools/g451_first_step.sbatch")
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256
         grep -Fxq "$(sha256sum "$staged/artifacts.sha256")" inputs.sha256
         cmp effective.nml "$staged/$member/effective.nml"
         cmp capacity.json "$staged/capacity.json")
        build_inputs+=("$first/artifacts.sha256" "$first/COMPLETE")
        if [[ $member == "$model" ]]; then
            first_run=$first
            reader=$first/ramses_final3d
            exe=$(awk '$2=="ramses_final3d"{print $1}' "$first/inputs.sha256")
            first_summary=$first/summary.json
        fi
    done
    if [[ $phase == l13_epoch ]]; then
        if [[ $model == l ]]; then use_refmap=true; else use_initial_balance=true; fi
    fi
elif [[ $finest == 13 && $model == l ]]; then
    [[ $# == 7 && $6 =~ ^[1-9][0-9]*$ && $7 =~ ^[a-f0-9]{40}$ ]]
    refmap_build=$base/builds/g451_capped_reader_l_$6
    (cd "$refmap_build"
     grep -Fxq G451_CAPPED_READER_L_BUILD_VERIFIED COMPLETE
     grep -Fxq "$7" revision.txt
     sha256sum --strict --status -c artifacts.sha256 parent.sha256 binary.sha256)
    reader=$refmap_build/source/bin/ramses_final3d
    exe=$(awk '$2=="source/bin/ramses_final3d"{print $1}' "$refmap_build/binary.sha256")
    build_inputs=("$refmap_build/artifacts.sha256")
    use_refmap=true
elif [[ $finest == 13 && $model == q ]]; then
    [[ $# == 7 && $6 =~ ^[1-9][0-9]*$ && $7 =~ ^[a-f0-9]{40}$ ]]
    balance_build=$base/builds/g451_l13_initial_q_$6
    (cd "$balance_build"
     grep -Fxq G451_L13_Q_INITIAL_BALANCE_BUILD_VERIFIED COMPLETE
     grep -Fxq "$7" revision.txt
     sha256sum --strict --status -c artifacts.sha256 parent.sha256 binary.sha256)
    reader=$balance_build/source/bin/ramses_final3d
    exe=$(awk '$2=="source/bin/ramses_final3d"{print $1}' "$balance_build/binary.sha256")
    build_inputs=("$balance_build/artifacts.sha256")
    use_initial_balance=true
fi
output_phase=$phase
if [[ $phase == common_epoch ]]; then output_phase=epoch; fi
out=$base/runs/${target}_${output_phase}_${model}_$SLURM_JOB_ID
free=$(df -B1 --output=avail "$base"|tail -1)
((free > 4*1024**3))
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch; echo "$rev" > revision.txt
cp "$reader" ramses_final3d
echo "$exe  ramses_final3d"|sha256sum --strict --status -c -
cp "$staged/capacity.json" .
cp "$staged/$nml" effective.nml
ln -s "$donor/ssp" ssp
for ((level=8; level<=finest; level++)); do
    ln -s "$staged/$model/ic$level" .
done
for s in check_qumond_cosmo_step check_grafic_zoom_reader; do git -C "$repo" show "$rev:tests/$s.py" >"$s.py"; done
show tools/g451_first_audit.py >check.py
show tools/lcdm_g434_trace_density.py >lcdm_g434_trace_density.py
if [[ $finest == 13 ]]; then
    clean_py - "$model" "$ranks" "$mem" <<'PYCODE' >memory_check.json
import json
import sys
from pathlib import Path

from check import check_reader_memory

model, ntasks, mem_mib = sys.argv[1:]
capacity = json.loads(Path('capacity.json').read_text())
result = check_reader_memory(capacity, model, int(ntasks), int(mem_mib))
print(json.dumps(result, indent=2, allow_nan=False))
PYCODE
fi
if [[ $write_checkpoint == false ]]; then
    if [[ $phase == newton ]]; then
        partner_id=${6:?verified QUMOND first step}
        [[ $partner_id =~ ^[0-9]+$ ]]
        partner=$base/runs/${target}_force_ref_q_$partner_id
        (cd "$partner"; grep -Fxq "${target^^}_FORCE_REFERENCE_VERIFIED q" COMPLETE
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
        for level in {8..12}; do [[ ic$level -ef "$partner/ic$level" ]]; done
        [[ ssp -ef "$partner/ssp" ]]
        cmp ramses_final3d "$partner/ramses_final3d"
        cmp effective.nml "$partner/effective.nml"
        cmp <(sed -n '/^module purge/,/^srun/p' job.sbatch) <(sed -n '/^module purge/,/^srun/p' "$partner/job.sbatch")
        grep -Fxq ' use_mond=.true.' effective.nml
        sed -i 's/^ use_mond=\.true\.$/ use_mond=.false./' effective.nml
        show tools/zoom_gravity_control.py >zoom_gravity_control.py
    fi
    clean_py check.py "$model" "$donor" >control.json
    echo "${target^^} $model $phase L$finest reader and first hydro step at z=99. $out/effective.nml. nstepmax=1 noutput=1 aout=1.1 (unreachable) tout=1e100 foutput=fbackup=1e9. Zero dumps or backups; free bytes $free." >policy.txt
else
    baseline=$base/analysis/zoom_first_mass_1801833
    if [[ $fixed_epoch == true ]]; then
        baseline=$base/analysis/zoom_first_mass_1801836
    fi
    (cd "$baseline"; grep -Fxq ZOOM_TAGGED_GAS_MASS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
    if [[ $fixed_epoch == true ]]; then
        cp "$first_summary" initial.json
    elif [[ $target == g451 ]]; then
        budget=$base/analysis/zoom_first_mass_1801836
        (cd "$budget"; grep -Fxq ZOOM_TAGGED_GAS_MASS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
        cp "$budget/$model.json" initial.json
    else
        if [[ $model == q ]]; then
            first_id=${6:?verified QUMOND first hydro step}
        else
            first_id=${7:?verified LCDM first hydro step}
        fi
        [[ $first_id =~ ^[0-9]+$ ]]
        first=$base/runs/${target}_first_${model}_$first_id
        (cd "$first"; grep -Fxq "${target^^}_INITIAL_STEP_VERIFIED $model" COMPLETE
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
        for level in {8..12}; do [[ ic$level -ef "$first/ic$level" ]]; done
        cmp effective.nml "$first/effective.nml"
        cmp ramses_final3d "$first/ramses_final3d"
        cp "$first/summary.json" initial.json
    fi
    cp "$baseline/$model.json" control.json
    show tools/zoom_epoch.py >zoom_epoch.py
    show tools/peak_qpp_p3_epoch.py >peak_qpp_p3_epoch.py
    options=()
    reference=$donor/output_00001/data_00001.h5
    if [[ $fixed_epoch == true ]]; then
        # The archived L12 pair fixes this first common scale factor.
        for pair in l:1801900 q:1801899; do
            member=${pair%:*}
            low=$base/runs/g451_epoch_${member}_${pair#*:}
            (cd "$low"
             grep -Fxq "G451_EPOCH_VERIFIED $member" COMPLETE
             sha256sum --strict --status -c artifacts.sha256)
            cp "$low/summary.json" "l12_epoch_$member.json"
            build_inputs+=("$low/artifacts.sha256" "$low/COMPLETE")
            if [[ $member == "$model" ]]; then
                reference=$low/output_00001/data_00001.h5
            fi
        done
        epoch=$(clean_py - <<'PYCODE'
import json
import math

with open("l12_epoch_l.json") as stream:
    lcdm = json.load(stream)
with open("l12_epoch_q.json") as stream:
    qumond = json.load(stream)
assert (lcdm["model"], qumond["model"]) == ("l", "q")
assert math.isclose(lcdm["aexp"], qumond["aexp"], rel_tol=1e-12)
print(format(qumond["aexp"], ".17g"))
PYCODE
        )
        options=(--fixed-aexp "$epoch")
    elif [[ $model == l ]]; then
        partner_id=${6:?QUMOND checkpoint job}
        [[ $partner_id =~ ^[0-9]+$ ]]
        partner=$base/runs/${target}_epoch_q_$partner_id
        (cd "$partner"; grep -Fxq "${target^^}_EPOCH_VERIFIED q" COMPLETE; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        for level in {8..12}; do [[ "$partner/ic$level" -ef "$staged/q/ic$level" ]]; done
        cp "$partner/summary.json" partner.json
        options=(--partner partner.json)
    fi
    clean_py zoom_epoch.py prepare "$model" "$reference" "${options[@]}" >policy.txt
fi
cat policy.txt
sha256sum job.sbatch revision.txt policy.txt effective.nml ramses_final3d *.json *.py ssp/* \
    "$staged"/{artifacts,views}.sha256 "${build_inputs[@]}" >inputs.sha256
show tools/zoom_hydro_runtime.sh >runtime.sh
if [[ $fixed_epoch == true ]]; then
    if [[ $phase == l13_epoch || -f $first_run/runtime.sh ]]; then
        cmp runtime.sh "$first_run/runtime.sh"
    else
        # The earlier L12 scripts kept the same runtime commands inline.
        cmp <(sed -n '/^module purge/,$p' runtime.sh) \
            <(sed -n '/^module purge/,/^srun/{ /^srun/d; p; }' "$first_run/job.sbatch")
    fi
fi
sha256sum runtime.sh >>inputs.sha256
source runtime.sh
if [[ $use_refmap == true ]]; then
    export RAR_GRAFIC_INIT_REFMAP=1
fi
if [[ $use_initial_balance == true ]]; then
    export RAR_GRAFIC_INIT_BALANCE=1
fi
# Sequential sink insertion is available only with use_mond. Both arms of
# this short force comparison use the supported fresh-sink path instead.
if [[ $phase == force_ref || $phase == newton ]]; then unset RAR_QUMOND_SEQUENTIAL_SEED; fi
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null
shopt -s nullglob
outputs=(output_[0-9]* backup_*); logs=(rank_*.log)
test "${#logs[@]}" = "$ranks"
if [[ $write_checkpoint == false ]]; then
    test "${#outputs[@]}" = 0
else
    test "${#outputs[@]}" = 1
    test "${outputs[0]}" = output_00001
    test -s output_00001/COMPLETE
fi
for f in "${logs[@]}";do
 if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$f";then exit 1;fi
done
if [[ $use_refmap == true ]]; then
    awk -v last="$finest" '
        /RAR_GRAFIC_INIT_REFMAP_V1/ {
            if ($2 != n+9 || $3 != 18) invalid=1
            n++
        }
        END {exit (invalid || n != last-8)}' rank_0.log
fi
if [[ $use_initial_balance == true ]]; then
    grep -Fq RAR_GRAFIC_INIT_BALANCE_V1 rank_0.log
    # The first four initial refinements must rebalance before creating L13.
    awk '/DEBUG init_refine: ilevel=[[:space:]]+13[[:space:]]/ {found=1; exit}
         /Load balancing AMR grid[.][.][.]/ {n++}
         END {exit !(found && n>=4)}' rank_0.log
fi
if [[ $write_checkpoint == false ]]; then
    audit_model=$model
    if [[ $phase == newton ]]; then audit_model=newton; fi
    clean_py check.py "$audit_model" >summary.json
    marker=INITIAL_STEP
    if [[ $phase == force_ref ]]; then marker=FORCE_REFERENCE; fi
    if [[ $phase == newton ]]; then
        clean_py zoom_gravity_control.py "$partner" "$out" >gravity.json
        marker=NEWTON_CONTROL
    fi
else
    grep -q 'Run completed' rank_0.log
    options=()
    if [[ $fixed_epoch == true ]]; then
        options=(--fixed-epoch --target "$epoch")
    elif [[ $model == l ]]; then
        epoch=$(clean_py -c 'import json; print(json.load(open("partner.json"))["aexp"])')
        options=(--target "$epoch")
    fi
    clean_py zoom_epoch.py measure "$model" output_00001/data_00001.h5 --cap 20 "${options[@]}" >summary.json
    sha256sum output_00001/{COMPLETE,data_00001.h5,info_00001.txt} >checkpoint.sha256
    marker=EPOCH
    if [[ $phase == l13_epoch ]]; then marker=L13_EPOCH; fi
fi
sha256sum rank_*.log >logs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 logs.sha256 policy.txt effective.nml control.json summary.json >artifacts.sha256
if [[ $phase == newton ]]; then sha256sum gravity.json >>artifacts.sha256; fi
if [[ $write_checkpoint == true ]]; then sha256sum checkpoint.sha256 >>artifacts.sha256; fi
echo "${target^^}_${marker}_VERIFIED $model" >COMPLETE
