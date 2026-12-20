# Verify the selected q_PP restart before matching it to a fresh LCDM run.
# The original MPI runner is unchanged. Check the timeout wrapper separately.
check_qpp_replay() (
    set -Eeuo pipefail
    local qid=$1
    [[ $qid =~ ^[0-9]+$ ]]
    cd "$base/runs/peak_qpp_segment_$qid"
    test "$(realpath .)" = "$base/runs/peak_qpp_segment_$qid"
    grep -Fxq "$qid" AUDITED
    test output_00002 -ef "$base/runs/peak_qpp_segment_1790641/output_00002"
    grep -Fxq QPP_320_VERIFIED COMPLETE
    grep -Fxq bef4d6ce61f190be113a4f08f130d8b6c11ff272 revision.txt
    cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_qpp_segment.sbatch")
    cd recovery
    grep -Fxq PEAK_Q320_TIMEOUT_REPLAY_VERIFIED COMPLETE
    grep -Fxq "job=$qid" origin.txt
    grep -Fxq 'predecessor=1790730' origin.txt
    grep -Fxq 'wrapper=807cf0b0d315ab9a62842f3ab270f984922f2628' origin.txt
    grep -Fxq '1790730|rar-qpp-q320|TIMEOUT|kjhan' accounting.txt
    cmp wrapper.sbatch <(git -C "$repo" show 807cf0b0d315ab9a62842f3ab270f984922f2628:provenance/tools/peak_q320_retry.sbatch)
    sha256sum --strict --status -c launch.sha256
)
