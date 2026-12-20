# Site-specific inputs for the read-only preflight and conditional rerun.
case "$site" in
    l_PP)
        previous=1789313
        prefix=peak_q320
        parent_name=peak_calibrated_segment_1789254
        parent_flag=REFERENCE_DUAL_L14_SEGMENT_VERIFIED
        parent_files=(inputs.sha256 artifacts.sha256 full.sha256 origin.txt)
        extra=(approved.sha256)
        inputs=31ef6f7f6013245ddc2f19a434c6e7ef668b7c3cf19b2706291eed293c7fef6e
        pin=91845fdcd8972e10a80d76be1a19c969cf8f7b46
        args=()
        marker=Q320_VERIFIED ;;
    q_PP)
        previous=1790730
        prefix=peak_qpp_segment
        parent_name=peak_qpp_segment_1790641
        parent_flag=QPP_SEGMENT_VERIFIED
        parent_files=(inputs.sha256 artifacts.sha256 full.sha256 site.json)
        extra=()
        inputs=645e0e274fb8bf383fee82597c4fb8bb7b24f5ca2f5f52dde21b585625dba303
        pin=bef4d6ce61f190be113a4f08f130d8b6c11ff272
        args=(320)
        marker=QPP_320_VERIFIED ;;
    *) exit 2 ;;
esac
parent=$base/runs/$parent_name
old=$base/runs/${prefix}_$previous
runner=provenance/tools/$prefix.sbatch
test "$old/output_00002" -ef "$parent/output_00002"
if [[ $site == l_PP ]];then test "$parent" -ef "$base/runs/peak_calibrated_segment_1782466";fi
