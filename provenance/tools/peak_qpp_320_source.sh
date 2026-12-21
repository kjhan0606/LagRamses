# Resolve only the original q_PP pair or its registered timeout replay.
q_run=peak_qpp_segment_1790730
l_run=peak_qpp_lsegment_1790736
case "$1" in
    original) ;;
    replay)
        q_run=peak_qpp_segment_1797577
        l_run=peak_qpp_lsegment_1797593
        source <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_replay_source.sh")
        check_qpp_replay 1797577
        q_root=$base/runs/$q_run
        sha256sum "$q_root/recovery"/{origin.txt,launch.sha256,COMPLETE} >qpp_route.sha256
        if [[ "$2" == ql ]]; then
            l_root=$base/runs/$l_run
            l_pin=6ad8607cdaf801feead7ecafaf5b948c39bfce75
            grep -Fxq 1797593 "$l_root/AUDITED"
            grep -Fxq "$l_pin" "$l_root/revision.txt"
            grep -Fxq QPP_LCDM_320_VERIFIED "$l_root/COMPLETE"
            cmp "$l_root/job.sbatch" <(git -C "$repo" show "$l_pin:provenance/tools/peak_qpp_lsegment.sbatch")
            grep -Fq "  $q_root/artifacts.sha256" "$l_root/inputs.sha256"
            sha256sum "$l_root"/{inputs.sha256,artifacts.sha256} >>qpp_route.sha256
        fi
        ;;
    *) echo 'Unknown q_PP step-320 source' >&2; return 2 ;;
esac
