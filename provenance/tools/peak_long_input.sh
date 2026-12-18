# Check the original and long-only inputs. Only the explicitly identified
# minmod replay can substitute a different executable.
verify_long_input() {
    local d=$1 original=$2 marker=$3
    if [[ $d == "$base/runs/peak_long_retry_1778502" ]];then
        local build=$base/builds/peak_retry_1778496
        local failed=$base/runs/peak_parent_qepoch_minmod_long_1777187
        [[ $marker == Q100_EPOCH_VERIFIED ]]
        marker=LONG_REPLAY_VERIFIED
        cmp "$build/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_retry_build_1778496/artifacts.sha256")
        (cd "$build";sha256sum --strict --status -c artifacts.sha256)
        cmp "$d/ramses_final3d" "$build/ramses_final3d"
        cmp "$original/ramses_final3d" "$failed/ramses_final3d"
        cmp "$d/effective.nml" "$failed/effective.nml"
        test "$(realpath "$d/ic8")" = "$(realpath "$failed/ic8")"
        cp "$d/checks.json" retry.json
        sha256sum retry.json >> inputs.sha256
    else
        cmp "$original/ramses_final3d" "$d/ramses_final3d"
    fi
    (cd "$d";grep -Fxq "$marker" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
