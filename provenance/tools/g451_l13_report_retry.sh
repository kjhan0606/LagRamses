# Reuse the registered read-only analysis after a Slurm infrastructure or resource failure.
create_retry_job(){
    local name=$1 script=$2 dependency=$3 memory=$4 wall=$5 partitions=$6
    shift 6
    local response job
    local options=(--no-requeue --kill-on-invalid-dep=yes --job-name="$name"
                   --partition="$partitions" --ntasks=1 --cpus-per-task=2 --mem="$memory"
                   --time="$wall" --dependency="$dependency" "$script" "$@")
    sbatch --test-only "${options[@]}" >"$name.preflight.txt" 2>&1 || return 1
    response=$(sbatch --parsable "${options[@]}") || return 1
    job=${response%%;*}
    [[ $job =~ ^[1-9][0-9]*$ ]] || return 1
    printf '%s\n' "$job" >"$name.job" || return 1
    scontrol write batch_script "$job" "$name.spooled.sbatch" >/dev/null || return 1
    cmp "$script" "$name.spooled.sbatch" || return 1
    printf '%s\n' "$job"
}

retry_first_common_report(){
    local memory=$1 walltime=$2
    case "$memory:$walltime" in
        12G:00:30:00|12G:01:00:00|24G:00:30:00) ;;
        *) return 2 ;;
    esac
    local registration=$base/analysis/g451_l13_report_register_1914873
    local recovery=$base/analysis/g451_l13_report_retry_$report
    local retry_report status_job report_rev queued
    (
        cd "$registration"
        grep -Fxq G451_L13_REPORT_SUBMITTED COMPLETE
        sha256sum --strict --status -c artifacts.sha256
        grep -Fxq "$report" report_job.txt
        grep -Fxq "$left $right" jobs.txt
        cmp job.sbatch report.spooled.sbatch
    )
    read -r report_rev <"$registration/revision.txt"
    [[ $report_rev =~ ^[a-f0-9]{40}$ ]]
    cmp "$registration/job.sbatch" <(git -C "$repo" show "$report_rev:provenance/tools/g451_l13_report.sbatch")
    grep -Fxq G451_PAIRED_READER_INPUTS_VERIFIED \
        "$base/initial_conditions/g451_reader_inputs_1914681/COMPLETE"
    if ! mkdir "$recovery"; then
        [[ -d $recovery && ! -L $recovery ]]
        if [[ -f $recovery/retry-jobs.json ]]; then
            cp "$recovery/retry-jobs.json" retry-jobs.json
            return
        fi
        printf '%s\n' '{"status":"existing_recovery_requires_review"}' >retry-jobs.json
        return
    fi
    (
        cd "$recovery"
        queued=$(squeue -h -u "$USER" -n rar-g451-l13-first-report -o '%i')
        if [[ -n $queued ]]; then
            printf '%s\n' '{"status":"first_report_already_active"}' >retry-jobs.json
            exit 0
        fi
        cp "$registration/job.sbatch" report.sbatch
        cp "$out/job.sbatch" status.sbatch
        # Both writers already passed the sealed-checkpoint check. Their IDs
        # remain inputs to the report, even if Slurm has purged them from memory.
        retry_report=$(create_retry_job rar-g451-l13-first-report "$recovery/report.sbatch" \
            "afterok:$SLURM_JOB_ID" "$memory" "$walltime" normal,normal1,normal2 \
            "$report_rev" first 1914681 "$left" "$right")
        status_job=$(create_retry_job rar-g451-l13-common-status "$recovery/status.sbatch" \
            "afterany:$retry_report" 1G 00:05:00 debug,normal,normal1,normal2 \
            "$rev" common "$left" "$right" "$retry_report" retry)
        printf '{"status":"registered","report_job":"%s","status_job":"%s"}\n' \
            "$retry_report" "$status_job" >retry-jobs.tmp
        mv retry-jobs.tmp retry-jobs.json
        sha256sum report.sbatch status.sbatch *.preflight.txt *.spooled.sbatch *.job retry-jobs.json >artifacts.sha256
    )
    cp "$recovery/retry-jobs.json" retry-jobs.json
}
