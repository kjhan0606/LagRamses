#!/bin/bash
#SBATCH --job-name=rar-g451-resume
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --time=40:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_resume_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_resume_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
shift
target=g451
case ${1:?zoom region or model} in
 g434|g451|g470|g1059|g487|g503) target=$1; shift ;;
esac
phase=resume; previous=epoch; marker=EPOCH; end_marker=RESUMED; prepare=prepare
readout=00001; writeout=00002; end_step=320; fixed_epoch=
route=
same=false
q_first_check=false
q_first_probe=
if [[ ${1:-} == --qumond-z39 || ${1:-} == --check-qumond-z39 ]]; then
    [[ $target == g451 && $2 =~ ^[1-9][0-9]*$ && $3 == q && $4 =~ ^[a-f0-9]{64}$ ]]
    parent_id=$2
    planned_deck=$4
    phase=z29
    if [[ $1 == --check-qumond-z39 ]];then
        [[ $# == 4 ]]
        q_first_check=true
        phase=z29_check
    else
        [[ $# == 5 && $5 =~ ^[1-9][0-9]*$ ]]
        q_first_probe=$base/runs/g451_z29_check_q_$5
    fi
    route=qfirst39; previous=z39; marker=Z39; end_marker=Z29; same=true
    readout=00005; writeout=00006; fixed_epoch=0.033333333333333333
    shift 2
elif [[ ${1:-} =~ ^--same-z(39|29|24|19|14|9|7|4|3|2|1)$ ]]; then
    # Fixed-size, high-rank continuation only. Recreate the preflight deck
    # from both immutable parent outputs, including live stars and sinks.
    [[ $target == g451 && $# == 5 && $2 =~ ^[1-9][0-9]*$ && $4 =~ ^[1-9][0-9]*$ && $2 != "$4" ]]
    [[ $5 =~ ^[a-f0-9]{64}$ ]]
    planned_deck=$5
    parent_id=$2
    same=true
    case $1 in
        --same-z39) route=same39; previous=z39; phase=z29; fixed_epoch=0.033333333333333333; number=5 ;;
        --same-z29) route=same29; previous=z29; phase=z24; fixed_epoch=0.04; number=6 ;;
        --same-z24) route=same24; previous=z24; phase=z19; fixed_epoch=0.05; number=7 ;;
        --same-z19) route=same19; previous=z19; phase=z14; fixed_epoch=0.066666666666666666; number=8 ;;
        --same-z14) route=same14; previous=z14; phase=z9; fixed_epoch=0.1; number=9 ;;
        --same-z9)  route=same9; previous=z9; phase=z7; fixed_epoch=0.125; number=10 ;;
        --same-z7)  route=same7; previous=z7; phase=z4; fixed_epoch=0.2; number=11 ;;
        --same-z4)  route=same4; previous=z4; phase=z3; fixed_epoch=0.25; number=12 ;;
        --same-z3)  route=same3; previous=z3; phase=z2; fixed_epoch=0.33333333333333331; number=13 ;;
        --same-z2)  route=same2; previous=z2; phase=z1; fixed_epoch=0.5; number=14 ;;
        --same-z1)  route=same1; previous=z1; phase=z0; fixed_epoch=1; number=15 ;;
    esac
    marker=${previous^^}; end_marker=${phase^^}
    printf -v alternate '%05d' "$((number+1))"
    if [[ $previous != z39 && $previous != z29 && $3 == q &&
          -f $base/runs/g451_${previous}_q_$2/output_$alternate/data_$alternate.h5 ]];then
        number=$((number+1))
    fi
    printf -v readout '%05d' "$number"
    printf -v writeout '%05d' "$((number+1))"
    shift 2
elif [[ ${1:-} == --from-z29 || ${1:-} == --ranked-z39 || ${1:-} == --ranked-z29 || ${1:-} == --recovered-z39 ]]; then
    # Bind the restart to the exact deck staged from the matching parent pair.
    [[ $target == g451 && $# == 5 && $2 =~ ^[0-9]+$ && $4 =~ ^[0-9]+$ && $2 != "$4" ]]
    [[ $5 =~ ^[a-f0-9]{64}$ ]]
    planned_deck=$5
    parent_id=$2
    if [[ $1 == --ranked-z39 ]];then
        [[ ( $3 == q && $2 == 1907888 && $4 == 1804895 ) || ( $3 == l && $2 == 1804895 && $4 == 1907888 ) ]]
        route=early; phase=z29; previous=z39; marker=Z39; end_marker=Z29
        fixed_epoch=0.033333333333333333; readout=00005; writeout=00006
    elif [[ $1 == --recovered-z39 ]];then
        [[ ( $3 == q && $2 != 1907888 ) ||
           ( $3 == l && $4 != 1907888 ) ]]
        route=early64; phase=z29; previous=z39; marker=Z39; end_marker=Z29
        fixed_epoch=0.033333333333333333; readout=00005; writeout=00006
    else
        route=standard
        phase=z24; previous=z29; marker=Z29; end_marker=Z24; fixed_epoch=0.04
        readout=00006; writeout=00007
        if [[ $1 == --ranked-z29 ]];then
            route=follow
        elif [[ $3 == q && -f $base/runs/g451_z29_q_$2/output_00007/data_00007.h5 ]]; then
            readout=00007; writeout=00008
        fi
    fi
    shift 2
elif [[ ${1:-} == --to-z34 || ${1:-} == --from-z34 ]]; then
    [[ $target == g451 && $# == 3 && $3 == q && $2 =~ ^[0-9]+$ ]] || exit 2
    parent_id=$2
    if [[ $1 == --to-z34 ]]; then
        [[ $parent_id == 1907888 ]] || exit 2
        phase=z34; previous=z39; marker=Z39; end_marker=Z34; prepare=z34
        readout=00005; writeout=00006; fixed_epoch=0.028571428571428571
    else
        phase=z29; previous=z34; marker=Z34; end_marker=Z29; prepare=z29_after_z34
        readout=00006; writeout=00007; fixed_epoch=0.033333333333333333
    fi
    shift 2
elif [[ ${1:-} == --from-z39 ]]; then
    phase=z29; previous=z39; marker=Z39; end_marker=Z29; prepare=z29
    readout=00005; writeout=00006; fixed_epoch=0.033333333333333333
    parent_id=${2:?redshift 39 job}
    [[ $parent_id =~ ^[0-9]+$ ]]
    shift 2
elif [[ ${1:-} == --from-621 ]]; then
    phase=z39; previous=step621; marker=STEP621; end_marker=Z39; prepare=z39
    readout=00004; writeout=00005; fixed_epoch=0.025
    parent_id=${2:?step 621 job}
    [[ $parent_id =~ ^[0-9]+$ ]]
    shift 2
elif [[ ${1:-} == --from-resume || ${1:-} == --from-extend ]]; then
    source_phase=$1
    parent_id=${2:?completed restart job}
    [[ $parent_id =~ ^[0-9]+$ ]]
    shift 2
    if [[ $source_phase == --from-extend ]]; then
        phase=step621; previous=extend; marker=EXTENDED; end_marker=STEP621; prepare=step621
        readout=00003; writeout=00004; end_step=621
    else
        phase=extend; previous=resume; marker=RESUMED; end_marker=EXTENDED; prepare=extend
        readout=00002; writeout=00003; end_step=480
    fi
fi
model=${1:?gravity model}
remap=false
llf_control=
llf_probe=
case ${3:-} in
 --llf-ranked)
    [[ $target == g451 && $phase == z39 && $previous == step621 && $model == l &&
       $parent_id == 1804836 && $# == 4 && $2 == 1804835 && $4 =~ ^[1-9][0-9]*$ ]]
    llf_control=--llf-control
    llf_probe=$base/runs/g451_z39_l32_llf_check_$4
    ;;
 --llf-control|--llf-control-check)
    [[ $target == g451 && $phase == z39 && $previous == step621 && $model == l &&
       $parent_id == 1804836 && $# == 3 && $2 == 1804835 ]]
    llf_control=$3
    if [[ $llf_control == --llf-control-check ]]; then phase=z39_llf_check; fi
    ;;
esac
if [[ ${2:-} == --remap ]]; then
    [[ $target == g451 && $phase == z29 && $previous == z39 && $model == q && $# == 2 ]] || exit 2
    remap=true
fi
audit_population=$same
if [[ $route == early64 ]];then audit_population=true;fi
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_resume.sbatch)
case $target in
 g434) q_parent=1803416; l_parent=1803417 ;;
 g451) q_parent=1801899; l_parent=1801900 ;;
 g470) q_parent=1802164; l_parent=1802165 ;;
 g1059) q_parent=1803619; l_parent=1803620 ;;
 g487)  q_parent=1803621; l_parent=1803622 ;;
 g503)  q_parent=1803623; l_parent=1803624 ;;
esac
case $model in
 q) id=$q_parent; ranks=16; mem=20480 ;;
 l) id=$l_parent; ranks=8; mem=32768 ;;
 *) exit 2 ;;
esac
preserve=1
layout=()
if [[ -n $route ]]; then
    if [[ $model == q ]];then
        ranks=64; mem=6144; other=l
    else
        ranks=32; mem=8192; other=q
        if [[ $same == true ]]; then mem=$SLURM_MEM_PER_CPU; fi
    fi
    preserve=0
    if [[ $route == follow || $same == true || ( $route == early64 && $model == q ) ]];then preserve=1;fi
    layout=(--reader-ranks "$ranks")
elif [[ -n $llf_probe ]]; then
    ranks=32
    mem=10240
    preserve=0
    layout=(--reader-ranks "$ranks")
fi
test "$SLURM_NTASKS" = "$ranks"
# Only a new G451 LCDM job starting from the verified z39 parent may
# request the smaller allocation. Recheck the actual history before MPI.
check_rss=false
if [[ -z $route && $target == g451 && $phase == z29 && $model == l && $SLURM_MEM_PER_CPU == 16384 ]]; then
    [[ $previous == z39 && $parent_id == 1804895 ]]
    check_rss=true
    mem=16384
fi
test "$SLURM_MEM_PER_CPU" = "$mem"
prior=$base/runs/${target}_${previous}_${model}_${parent_id:-$id}
(cd "$prior"
 grep -Fxq "${target^^}_${marker}_VERIFIED $model" COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256 checkpoint.sha256)
out=$base/runs/${target}_${phase}_${model}_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch; echo "$rev" >revision.txt
cp "$prior"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
for dir in ic{8..12} ssp; do ln -s "$prior/$dir" .; done
mkdir "output_$readout"
for file in COMPLETE "info_$readout.txt" "data_$readout.h5"; do ln -s "$prior/output_$readout/$file" "output_$readout/"; done
if [[ $same == true && $model == l && -f $prior/output_$readout/POISSON_PHI_VALID ]];then
    grep -Fxq LAGRAMSES_POISSON_PHI_VALID_V1 "$prior/output_$readout/POISSON_PHI_VALID"
    ln -s "$prior/output_$readout/POISSON_PHI_VALID" "output_$readout/"
fi
for script in zoom_resume.py zoom_epoch.py peak_qpp_p3_epoch.py zoom_hydro_runtime.sh; do show "$script" >"$script"; done
# Check the environment used to generate the linked checkpoint.
if [[ $previous != epoch ]]; then
    cmp zoom_hydro_runtime.sh "$prior/zoom_hydro_runtime.sh"
elif grep -Fxq 'source runtime.sh'  "$prior/job.sbatch"; then
    grep -E '^[0-9a-f]{64}  runtime[.]sh$' "$prior/inputs.sha256" | (cd "$prior"; sha256sum --strict --status -c -)
    cmp zoom_hydro_runtime.sh "$prior/runtime.sh"
else
    cmp <(tail -n +2 zoom_hydro_runtime.sh) <(sed -n '/^module purge$/,/^fi$/p' "$prior/job.sbatch")
fi
py(){ env -u PYTHONPATH -u PYTHONOPTIMIZE -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$@"; }
resource_files=()
if [[ $previous == z34 ]]; then
    # A successful intermediate dump does not guarantee enough time
    # for the remaining interval. Use its measured cost before MPI.
    for script in g451_window.py g451_resources.py g451_budget.py zoom_checkpoint_outlook.py; do
        show "$script" >"$script"
    done
    for name in resume_q_1802555 extend_q_1804769 step621_q_1804835 z39_q_1907888; do
        dir=$base/runs/g451_$name
        (cd "$dir"; sha256sum --strict --status -c artifacts.sha256
         grep -Fxq "$(sha256sum rank_0.log)" logs.sha256
         grep -E '  output_[0-9]+/info_[0-9]+[.]txt$' checkpoint.sha256 |sha256sum --strict --status -c -)
        sha256sum "$dir"/{artifacts.sha256,logs.sha256,checkpoint.sha256} >>history.sha256
    done
    sacct -P --units=K -j "1801899,1802555,1804769,1804835,1907888,$parent_id" \
        -o JobID,State,ExitCode,ElapsedRaw,AllocCPUS,NTasks,MaxRSS,MaxRSSTask,ReqMem >rss.psv
    py g451_window.py "$prior" >resources.json
    cat resources.json
    resource_files=(rss.psv history.sha256)
fi
if [[ $check_rss == true ]]; then
    show g451_resources.py >g451_resources.py
    sacct -P --units=K -j 1801900,1802556,1804770,1804836,1804895 \
        -o JobID,State,ExitCode,ElapsedRaw,AllocCPUS,NTasks,MaxRSS,MaxRSSTask,ReqMem >rss.psv
    py g451_resources.py verify "$prior" >resources.json
    cat resources.json
    resource_files=(rss.psv)
fi
options=()
if [[ -n $route && $route != qfirst39 ]];then
    partner=$base/runs/g451_${previous}_${other}_$2
    (cd "$partner"; grep -Fxq "G451_${marker}_VERIFIED $other" COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    cp "$partner/summary.json" partner.json
    resource_files=("$partner/artifacts.sha256")
    if [[ $same == true ]];then
        (cd "$partner";sha256sum --strict --status -c inputs.sha256 logs.sha256 checkpoint.sha256)
        resource_files+=("$partner/checkpoint.sha256")
        if [[ -f output_$readout/POISSON_PHI_VALID ]];then resource_files+=("output_$readout/POISSON_PHI_VALID");fi
    fi
elif [[ $model == l ]]; then
    qid=${2:?QUMOND continuation job}
    [[ $qid =~ ^[0-9]+$ ]]
    if [[ -n ${fixed_epoch:-} ]]; then
        partner=$base/runs/${target}_${previous}_q_$qid
        (cd "$partner"; grep -Fxq "${target^^}_${marker}_VERIFIED q" COMPLETE; sha256sum --strict --status -c artifacts.sha256)
        cp "$partner/summary.json" partner.json
    else
        partner=$base/runs/${target}_${phase}_q_$qid
        (cd "$partner"; grep -Fxq "${target^^}_${end_marker}_VERIFIED q" COMPLETE; sha256sum --strict --status -c artifacts.sha256)
        cp "$partner/summary.json" partner.json
        cp "$partner/overlap.json" q_start.json
        py -c 'import json,numpy as np,sys; a,b=[json.load(open(p)) for p in sys.argv[1:]]; np.testing.assert_allclose(a["aexp"],b["saved_aexp"],rtol=1e-11,atol=0)' "$prior/summary.json" q_start.json
    fi
    options=(partner.json)
fi
if [[ -n $route ]];then
    show g451_rank_epoch.py >g451_rank_epoch.py
    show g451_writer.py >g451_writer.py
    show g451_live_header.py >g451_live_header.py
    route_args=("$route")
    if [[ $audit_population == true ]];then
        show g451_population.py >g451_population.py
        git -C "$repo" show "$rev:patch/lagRamses/aux/validate_smbh_capture_ledger.py" \
            >validate_smbh_capture_ledger.py
        resource_files+=("$prior/output_$readout/header_$readout.txt")
    fi
    if [[ $same == true && $route != qfirst39 ]];then
        route_args+=("$partner")
    fi
    py g451_rank_epoch.py "$model" "$prior" "$readout" "$ranks" "$base/builds" "${route_args[@]}" >policy.json
    py - "$preserve" "$same" "$mem" <<'PYCODE'
import json
import sys

from g451_rank_epoch import fixed_memory_gib

with open("policy.json") as stream:
    policy = json.load(stream)
assert int(policy["preserve_hilbert"]) == int(sys.argv[1])
if sys.argv[2] == "true":
    assert int(sys.argv[3]) == 1024*fixed_memory_gib(policy["model"], policy["hydro_transport"])
PYCODE
    echo "$planned_deck  effective.nml" | sha256sum --strict --status -c -
    if [[ $q_first_check == true ]]; then
        printf '%s\n' "$planned_deck" >planned.sha256
        resource_files+=(planned.sha256)
        py - <<'PYCODE'
import json
from pathlib import Path

from g451_rank_epoch import replace

policy_path = Path("policy.json")
deck = Path("effective.nml")
policy = json.loads(policy_path.read_text())
stop = policy["start_step"] + 2
text = replace(deck.read_text(), "nstepmax", policy["nstepmax"], stop)
deck.write_text(replace(text, "aout", format(policy["scheduled_aout"], ".17g"), "1.1"))
policy.update(nstepmax=stop, scheduled_aout=1.1, expected_new_dumps=0)
policy_path.write_text(json.dumps(policy, indent=2)+"\n")
PYCODE
    elif [[ -n $q_first_probe ]]; then
        (cd "$q_first_probe"
         test ! -e FAILED
         grep -Fxq 'G451_Q39_FIXED_RESTART_VERIFIED' COMPLETE
         grep -Fxq "$rev" revision.txt
         grep -Fxq "$planned_deck" planned.sha256
         sha256sum --strict --status -c inputs.sha256 logs.sha256 artifacts.sha256)
        test "$q_first_probe/output_$readout/data_$readout.h5" -ef "$prior/output_$readout/data_$readout.h5"
        resource_files+=("$q_first_probe/artifacts.sha256" "$q_first_probe/planned.sha256")
    fi
    printf 'G451 hydro zoom %s to %s, MPI ranks %s, %s MiB per rank, foutput=fbackup=1000000000\n' "$previous" "$phase" "$ranks" "$mem"
    cat effective.nml
else
    py zoom_resume.py "$prepare" "$model" "$prior" "${options[@]}" >policy.json
fi
if [[ -n $llf_control ]]; then
    reference=$base/runs/g451_z39_l_1804895
    cmp effective.nml "$reference/effective.nml"
    grep -Fxq "$(sha256sum effective.nml)" "$reference/inputs.sha256"
    for module in g451_rank_epoch.py g451_writer.py; do show "$module" >"$module"; done
    if [[ -n $llf_probe ]]; then
        (cd "$llf_probe"
         test ! -e FAILED
         grep -Fxq G451_LLF32_RESTART_VERIFIED COMPLETE
         sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
        test "$llf_probe/output_$readout" -ef "$prior/output_$readout"
        cmp zoom_hydro_runtime.sh "$llf_probe/zoom_hydro_runtime.sh"
        resource_files+=("$llf_probe/artifacts.sha256" "$llf_probe/inputs.sha256")
    fi
    py - "$llf_control" "$llf_probe" <<'PY'
import json
from pathlib import Path
import sys

from g451_rank_epoch import edit_hydro_transport, replace

deck = Path('effective.nml')
policy_path = Path('policy.json')
policy = json.loads(policy_path.read_text())
transport = 'llf_sonic_minmod'
text = edit_hydro_transport(deck.read_text(), transport)
policy['hydro_transport'] = transport
if sys.argv[2]:
    probe = Path(sys.argv[2])
    comparison = json.loads((probe/'comparison.json').read_text())
    assert comparison['input_step'] == policy['start_step'] == 772
    assert comparison['completed_updates'] == 2 and comparison['hydro_transport'] == transport
    assert comparison['saved_writer_ranks'] == 8 and comparison['tested_ranks'] == 32
    text = replace(text, 'ngridmax', 5000000, 0)
    text = replace(text, 'npartmax', 32000000, 0)
    check = replace(text, 'nstepmax', 1284, 774)
    check = replace(check, 'aout', format(1/40, '.17g'), '1.1')
    assert (probe/'effective.nml').read_text() == check
    policy.update(route='llf32', model='l', redshift=39, writer_ranks=8, reader_ranks=32,
                  preserve_hilbert=False, input_number=4, output_number=5, nstepmax=1284)
if sys.argv[1] == '--llf-control-check':
    nstepmax = policy['start_step'] + 2
    text = replace(text, 'nstepmax', policy['start_step'] + 512, nstepmax)
    text = replace(text, 'aout', format(policy['scheduled_aout'], '.17g'), '1.1')
    policy.update(scheduled_aout=1.1, expected_new_dumps=0, nstepmax=nstepmax)
deck.write_text(text)
policy_path.write_text(json.dumps(policy, indent=2)+'\n')
PY
fi
cat policy.json
if [[ $remap == true ]]; then
    show g451_remap_restart.py >g451_remap_restart.py
    py g451_remap_restart.py stage "$prior" "$base/builds/peak_delta_build_1804913" >guess.json
    cat guess.json
elif [[ -n $llf_probe ]]; then
    cp "$llf_probe/ramses_final3d" .
    grep -Fxq "$(sha256sum ramses_final3d)" "$llf_probe/inputs.sha256"
elif [[ -z $route ]];then
    cp "$prior/ramses_final3d" .
fi
if [[ -n $llf_control && -z $llf_probe ]]; then
    cmp ramses_final3d "$reference/ramses_final3d"
    grep -Fxq "$(sha256sum ramses_final3d)" "$reference/inputs.sha256"
fi
if [[ $phase == z34 || $previous == z34 ]]; then
    echo "4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9  ramses_final3d" | sha256sum --strict --status -c -
fi
sha256sum job.sbatch revision.txt effective.nml ramses_final3d *.json *.py "${resource_files[@]}" zoom_hydro_runtime.sh ssp/* "$prior"/{checkpoint,artifacts}.sha256 >inputs.sha256
source zoom_hydro_runtime.sh
export RAR_HDF5_PRESERVE_HILBERT="$preserve"
capture_options=()
if [[ $model == q && $same == true ]]; then
    mode=$(py -c 'import json; print(json.load(open("policy.json")).get("capture", {}).get("output_mode", 127))')
    [[ $mode == 127 || $mode == 255 ]]
    if [[ $mode == 255 ]]; then
        export RAR_QUMOND_POST_FEEDBACK_CAPTURE=1
        capture_options=(--qumond-capture)
    fi
fi
# Match the LCDM birth records without logging every subsequent SSP update.
if [[ $target == g451 && $model == q ]]; then
    export RAR_STELLAR_BIRTH_LEDGER=1
fi
if [[ $remap == true ]]; then
    switches=$(py -c 'import json; print(" ".join(json.load(open("guess.json"))["switches"]))')
    for key in $switches; do export "$key=1"; done
fi
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null
shopt -s nullglob
logs=(rank_*.log); outputs=(output_[0-9]*); backups=(backup_*)
test "${#logs[@]}" = "$ranks"
if [[ -n $llf_control ]]; then
    grep -Fq 'MUSCL: minmod with sound speed velocity slope limit' rank_0.log
    grep -Fq 'FFT direct solve DONE' rank_0.log
    if grep -Eiq 'NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}";then exit 1;fi
fi
if [[ $llf_control == --llf-control-check ]]; then
    test "${outputs[*]}" = "output_$readout"
    test "${#backups[@]}" = 0
    grep -q 'Run completed' rank_0.log
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|nonpositive|godunov[+]sync lev=|Too many iterations in solve_cooling' "${logs[@]}"; then exit 1; fi
    py zoom_resume.py compare l "$prior" "output_$readout/data_$readout.h5" >overlap.json
    py - <<'PY' >budget.json
import json
from pathlib import Path
import re

import numpy as np

from check_qumond_cosmo_step import records

policy = json.loads(Path('policy.json').read_text())
log = re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*', 'RAR_GLOBAL_INVENTORY_V1',
             Path('rank_0.log').read_text())
start = policy['start_step']
initial, = records(log, 'RAR_GLOBAL_INVENTORY_V1before_agn', 33)[:1]
gas = records(log, 'RAR_GLOBAL_INVENTORY_V1after_cooling', 33)
np.testing.assert_array_equal(gas[:, 0], [start, start+1])
np.testing.assert_array_equal(gas[:, [22, 24, 32]], np.broadcast_to(
    initial[[22, 24, 32]], (len(gas), 3)))
np.testing.assert_allclose(gas[:, 3], initial[3], rtol=1.e-10, atol=0.)
assert np.all(gas[:, 7] > 0) and np.all(np.diff(gas[:, 1]) > 0)
print(json.dumps(dict(transport=policy['hydro_transport'], first_saved_step=start,
    final_step=start+len(gas), final_aexp=float(gas[-1, 1]), steps=len(gas),
    maximum_relative_gas_mass_error=float(np.max(abs(gas[:, 3]/initial[3]-1))),
    new_snapshots=0), indent=2))
PY
    sha256sum --strict --status -c inputs.sha256
    sha256sum policy.json inputs.sha256 overlap.json budget.json "${logs[@]}" >artifacts.sha256
    echo G451_LLF_CONTROL_VERIFIED >COMPLETE
    exit 0
fi
if [[ $q_first_check == true ]]; then
    [[ ${outputs[*]} == "output_$readout" && ${#backups[@]} == 0 ]]
    for marker in 'Run completed' 'MUSCL: minmod with sound speed velocity slope limit' \
        'FFTW3 CPU direct Poisson solver enabled' 'RAR_QUMOND_FFT_PRECOND_V1'; do
        grep -Fq "$marker" rank_0.log
    done
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|nonpositive|godunov[+]sync lev=|Too many iterations in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}"; then exit 1; fi
    py zoom_resume.py compare q "$prior" "output_$readout/data_$readout.h5" "${layout[@]}" >overlap.json
    py - "$prior" <<'PYCODE' >verification.json
import json
from pathlib import Path
import re
import sys

import numpy as np
from check_qumond_cosmo_step import records

state = json.loads((Path(sys.argv[1])/"summary.json").read_text())
log = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1", Path("rank_0.log").read_text())
gas = records(log, "RAR_GLOBAL_INVENTORY_V1after_native_birth", 34)
assert state["particles"] == state["sinks"] == 0
np.testing.assert_array_equal(gas[:, 0], [state["step"], state["step"]+1])
np.testing.assert_allclose(gas[:, 3], state["gas_mass_box"], rtol=1.e-9, atol=0)
np.testing.assert_allclose(gas[:, 21], state["tagged_mass_box"], rtol=1.e-9, atol=0)
assert np.all(gas[:, 7] > 0) and np.all(gas[:, 23:] == 0)
assert state["aexp"] < gas[0, 1] < gas[1, 1]
print(json.dumps(dict(first_step=state["step"], updates=len(gas), last_aexp=gas[-1, 1],
                      new_snapshots=0, backups=0), indent=2))
PYCODE
    sha256sum --strict --status -c inputs.sha256
    sha256sum "${logs[@]}" >logs.sha256
    sha256sum policy.json inputs.sha256 planned.sha256 overlap.json verification.json logs.sha256 >artifacts.sha256
    echo G451_Q39_FIXED_RESTART_VERIFIED >COMPLETE
    exit 0
fi
test "${outputs[*]}" = "output_$readout output_$writeout"
test "${#backups[@]}" = 0
test -L "output_$readout/data_$readout.h5"
test ! -L "output_$writeout/data_$writeout.h5"
grep -q 'Run completed' rank_0.log
for f in "${logs[@]}"; do
 if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$f";then exit 1;fi
done
py zoom_resume.py compare "$model" "$prior" "output_$readout/data_$readout.h5" "${layout[@]}" >overlap.json
extra=()
if [[ -n $route ]];then
    grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
    if grep -Eiq 'NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}";then exit 1;fi
    if [[ $model == l ]];then
        grep -Fq 'FFT direct solve DONE' rank_0.log
        grep -Eq 'RAR_LCDM_RESTORED_DM_V1 +51043042 *$' rank_0.log
        py - "$writeout" "$ranks" >header.json <<'PY'
from g451_live_header import counts
from pathlib import Path
import json, sys
check = counts(Path("output_"+sys.argv[1]))
assert check["match"] and check["ranks"] == int(sys.argv[2])
assert check["hdf5"]["dm"] == 51043042
print(json.dumps(check, indent=2))
PY
        extra=(header.json)
    else
        grep -Fq 'RAR_QUMOND_FFT_PRECOND_V1' rank_0.log
    fi
fi
if [[ $remap == true ]]; then
    py g451_remap_restart.py audit >guess_result.json
    extra=(guess.json guess_result.json)
fi
if [[ -n ${fixed_epoch:-} ]]; then
    options=(--fixed-epoch --target "$fixed_epoch")
elif [[ $model == l ]]; then
    epoch=$(py -c 'import json; print(json.load(open("partner.json"))["aexp"])')
    options=(--target "$epoch")
else
    options=(--qumond-step "$end_step")
fi
py zoom_epoch.py measure "$model" "output_$writeout/data_$writeout.h5" --cap 20 "${options[@]}" "${capture_options[@]}" >summary.json
if [[ -n $llf_probe ]]; then
    py -c 'from pathlib import Path; from g451_rank_epoch import verify_l32_z39; print(verify_l32_z39(Path.cwd()))'
elif [[ -n $route ]];then
    py -c 'import sys,pathlib,g451_rank_epoch as r; print(r.verify_output(pathlib.Path.cwd(), sys.argv[1]))' "$model"
fi
if [[ $audit_population == true ]];then
    writer=()
    if [[ $route == early64 ]];then
        writer=("$(py -c 'import json; print(json.load(open("policy.json"))["writer_ranks"])')")
    fi
    py g451_population.py "$model" "$prior/output_$readout/data_$readout.h5" \
        "output_$writeout/data_$writeout.h5" "$ranks" "$prior" "${writer[@]}" >population.json
    extra+=(population.json "output_$writeout/header_$writeout.txt")
    # Pin the same bytes the inventory audit used, including events after the output.
    ledger=smbh_capture_ledger_v1.jsonl
    ledger_sha=$(py -c 'import json; print(json.load(open("population.json"))["sink_captures"]["ledger_sha256"] or "")')
    if [[ -n $ledger_sha ]]; then
        [[ -f $ledger && ! -L $ledger ]]
        echo "$ledger_sha  $ledger" | sha256sum --strict --status -c -
        extra+=("$ledger")
    else
        [[ ! -e $ledger && ! -L $ledger ]]
    fi
fi
py -c 'import json; a,b=[json.load(open(p)) for p in ("overlap.json","summary.json")]; assert a["saved_aexp"]<b["aexp"] and a["step"]<b["step"]'
(cd "$prior"; sha256sum --strict --status -c checkpoint.sha256)
sha256sum --strict --status -c inputs.sha256
sha256sum rank_*.log >logs.sha256
sha256sum "output_$writeout"/{COMPLETE,"data_$writeout.h5","info_$writeout.txt"} >checkpoint.sha256
sha256sum job.sbatch revision.txt inputs.sha256 policy.json overlap.json summary.json logs.sha256 checkpoint.sha256 "${extra[@]}" >artifacts.sha256
echo "${target^^}_${end_marker}_VERIFIED $model" >COMPLETE
