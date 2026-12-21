# The verified 621-step q_PP restart and its fresh matched LCDM output.
q=$base/runs/peak_z49_leg_1803889
l=$base/runs/peak_zoom_l49_1803898
qrev=fd1f22a118fd2f894eecfac143cca9e6a059064e
lrev=f2657cf3dd64813828607f0c534df5e9c1b67272
qflag='Z49_LEG_VERIFIED q_PP 1797577 621'
lflag='ZOOM_L49_VERIFIED q_PP'
for model in q l; do
    dir=${!model}
    key=${model}rev
    flag=${model}flag
    grep -Fxq "${!key}" "$dir/revision.txt"
    grep -Fxq "${!flag}" "$dir/COMPLETE"
done
grep -Fxq 1803898 "$l/AUDITED"
cmp "$q/job.sbatch" <(git -C "$repo" show "$qrev:provenance/tools/peak_z49_leg.sbatch")
cmp "$l/job.sbatch" <(git -C "$repo" show "$lrev:provenance/tools/peak_zoom_l49.sbatch")
grep -Fq "  $q/artifacts.sha256" "$l/inputs.sha256"
grep -Fq '  chain.json' "$l/inputs.sha256"
grep -Fq '  output_00007/data_00007.h5' "$q/full.sha256"
qfile=$q/output_00007/data_00007.h5
