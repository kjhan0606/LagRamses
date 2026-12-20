# Source in a fresh analysis directory. Arguments are the two producer IDs.
# A third argument of "q" selects a comparison to Newtonian baryons only.
route_job=$1
route_l=$2
git -C "$repo" show "$rev:provenance/tools/peak_q320_route.py" >peak_q320_route.py
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB peak_q320_route.py "$route_job" 320 >q_route.txt
read -r route_root route_num route_a route_first <q_route.txt
route_dir=${route_root##*/}
if [[ ${3:-ql} != q ]];then
    [[ $route_l =~ ^[0-9]+$ ]]
    route_l_dir=peak_calibrated_lsegment_$route_l
    if [[ $route_l == 1789434 && $route_job == 1789313 ]];then
        grep -Fq "  $route_root/summary.json" "$base/runs/$route_l_dir/inputs.sha256"
    else
        cmp q_route.json "$base/runs/$route_l_dir/q_route.json"
    fi
fi
# The Python verifier has already checked the back links at each hop.
if [[ $route_num == 00004 ]];then
    test "$route_root/output_00003" -ef "$base/runs/peak_split_1796620/output_00003"
    test "$base/runs/peak_split_1796620/output_00002" -ef "$base/runs/peak_calibrated_segment_1789254/output_00002"
else
    test "$route_root/output_00002" -ef "$base/runs/peak_calibrated_segment_1789254/output_00002"
fi
sha256sum peak_q320_route.py peak_q320_stage.sh q_route.json q_route.txt >>inputs.sha256
