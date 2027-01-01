#!/bin/bash
#SBATCH --job-name=rar-g451-joint-wait
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_joint_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_joint_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
py=/home/kjhan/miniconda3/bin/python
rev=$1 mode=$2 prerequisite=$3 id=${SLURM_JOB_ID:?}
[[ $# == 7 && $rev =~ ^[a-f0-9]{40}$ && $mode =~ ^(wait|measure)$ ]]
registrations=("${@:4}")  # first-RAR, z49, z39, z29
for job in "${registrations[@]}"; do [[ $job =~ ^[1-9][0-9]*$ && $job != "$id" ]]; done
[[ $prerequisite =~ ^[1-9][0-9]*$ && $id =~ ^[1-9][0-9]*$ && $id != "$prerequisite" ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_joint_rar.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_joint_${mode}_$id
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$prerequisite" >prerequisite.txt
printf '%s\n' "${registrations[@]}" >registrations.txt
echo 'Read verified first-RAR products and register a restart plan for a measured lack of common support.' >policy.txt
for name in g451_first_rar_observer g451_z49_registration g451_l13_history; do
    show "$name.py" >"$name.py"
done
observe(){ "$py" -sB g451_first_rar_observer.py "$base" "${registrations[@]}"; }
observe >observed.json
read -r status next < <("$py" -IsB -c '
import json
row=json.load(open("observed.json"))
print(row["status"],row.get("job",row.get("comparison_job","-")))')
products=(registrations.txt)
if [[ $mode == wait ]]; then
    [[ $SLURM_MEM_PER_NODE == 2048 ]]
    # A successor can depend only on a new receipt or a completed comparison.
    # Stop on missing, failed or repeated prerequisites. Never poll Slurm.
    case "$status" in
        waiting|ready)
            [[ $next =~ ^[1-9][0-9]*$ && $next != "$id" ]]
            dependencies=$id
            child=measure
            mem=8G
            wall=02:00:00
            if [[ $status == waiting ]]; then
                [[ $next != "$prerequisite" ]]
                squeue -h -u "$USER" -o '%i|%j|%T' | awk -F'|' -v job="$next" \
                    '$1==job && $2~/^rar-g451-ic-resolution-/ && $3~/^(PENDING|RUNNING|CONFIGURING|COMPLETING)$/ {print $0}' >waiting.psv
                if [[ -s waiting.psv ]]; then
                    dependencies=$id:$next
                else
                    # The final output can arrive between the observation and squeue.
                    observe >after.json
                    "$py" -IsB -c '
import json, sys
r = json.load(open("after.json"))
assert r["status"] != "waiting" or r["job"] != sys.argv[1], "No live or successful parent"
' "$next"
                    products+=(after.json)
                fi
                products+=(waiting.psv)
                child=wait
                mem=2G
                wall=00:10:00
            fi
            args=(--no-requeue --kill-on-invalid-dep=yes --dependency="afterok:$dependencies"
                  --job-name="rar-g451-joint-$child" --partition=normal,normal1,normal2
                  --ntasks=1 --cpus-per-task=1 --nice=100 --mem="$mem" --time="$wall"
                  --chdir="$out" "$out/job.sbatch" "$rev" "$child" "$next" "${registrations[@]}")
            sbatch --test-only "${args[@]}" >scheduler.txt 2>&1
            claim=$base/analysis/g451_joint_${registrations[0]}_${child}_$next
            mkdir "$claim"
            echo "$id" >"$claim/registrar"
            receipt=$(sbatch --parsable "${args[@]}" 2>submit.err)
            job=${receipt%%;*}
            [[ $job =~ ^[1-9][0-9]*$ ]]
            echo "$job" >child.txt
            cp child.txt "$claim/"
            products+=(scheduler.txt child.txt)
            ;;
        review)
            "$py" -IsB -c 'import json
assert json.load(open("observed.json"))["reason"] in {
"no-comparable-epoch", "resource-review", "earlier-science-epoch"}'
            ;;
        *) exit 1 ;;
    esac
else
    [[ $SLURM_MEM_PER_NODE == 8192 && $status == ready && $prerequisite == "$next" ]]
    for name in g451_joint_rar g451_gas_weights test_g451_gas_weights g451_selection test_g451_selection g451_rotation_shape g451_force_ordering g451_pressure g451_radial_purity analyze_qumond_spherical_reference g451_equal_acceleration g451_sky_rotation g451_galaxy_figure \
        zoom_stellar_groups \
        lcdm_g205_spatial_refinement_z49 rar_zoom_gas_rotation rar_zoom_matched_rar rar_zoom_force_convergence \
        ngc2403_radial_contrast ramses_snapshot_units test_g451_equal_acceleration test_g451_joint_rar \
        test_g451_radial_purity g451_sparc test_g451_sparc g451_joint_resume g451_l13_resume_guard; do
        show "$name.py" >"$name.py"
    done
    "$py" -sB -m unittest -v test_g451_radial_purity test_g451_joint_rar test_g451_sparc test_g451_selection test_g451_gas_weights >tests.log 2>&1 || { cat tests.log >&2; exit 1; }
    "$py" -sB g451_joint_rar.py "$base" observed.json
    observe >verified.json
    cmp observed.json verified.json
    products+=(tests.log joint.json projected-l12.json verified.json)
    # The observational comparison cannot change the native decision. Keep
    # the paired measurement available if the external tables are missing.
    if "$py" -IsB -c 'import json; raise SystemExit(json.load(open("joint.json"))["status"]!="matched_support")'; then
        for input in /home/kjhan/BackUP/rar/data/sparc/{SPARC_Lelli2016c,MassModels_Lelli2016c}.mrt \
                     "$base/analysis/sparc_reconstruct_448184/candidate_rows.csv"; do
            ln -s "$input" .
        done
        if "$py" -sB g451_sparc.py --joint >sparc.log 2>&1; then
            echo covered_intervals_evaluated >sparc-status.txt
            products+=(sparc.json)
        else
            echo comparison_failed >sparc-status.txt
            cat sparc.log >&2
        fi
        products+=(sparc.log)
    else
        echo no_clean_common_interval >sparc-status.txt
    fi
    products+=(sparc-status.txt)
    show g451_l13_restart.sbatch >restart.sbatch
    show g451_ic_resolution.sbatch >resolution.sbatch
    # A resumed planner depends on this job and rechecks its completed
    # measurement before it can submit either hydro writer.
    if "$py" -sB g451_joint_resume.py resume "$base" "$rev" "$id" >resume-registration.json 2>resume-registration.err; then
        echo evaluated >resume-status.txt
        if "$py" -sB g451_joint_resume.py follow "$base" "$rev" "$id" >followup-registration.json 2>followup-registration.err; then
            echo evaluated >followup-status.txt
        else
            echo registration_failed >followup-status.txt
            cat followup-registration.err >&2
        fi
    else
        echo registration_failed >resume-status.txt
        echo awaiting_resume_registration >followup-status.txt
        touch followup-registration.json followup-registration.err
        cat resume-registration.err >&2
    fi
    products+=(restart.sbatch resolution.sbatch resume-registration.json resume-registration.err resume-status.txt
               followup-registration.json followup-registration.err followup-status.txt)
fi
sha256sum job.sbatch revision.txt prerequisite.txt policy.txt *.py observed.json "${products[@]}" >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo "G451_JOINT_RAR_VERIFIED $mode $status" >COMPLETE
