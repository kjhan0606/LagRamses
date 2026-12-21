#!/bin/bash
#SBATCH --job-name=rar-shell-offset
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_shell_offset_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_shell_offset_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_shell_offset.sbatch)
out=$base/analysis/peak_shell_offset_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
show tools/peak_shell_offset.py >audit.py
# Only the l_PP split branch reads step 320 from the fourth checkpoint.
q320=1792225
case "$2-${3:-original}" in
    8-original|160-original|320-original) l320=1792224 ;;
    320-split) l320=1798970 ;;
    320-both-recovered) l320=1798970; q320=1804276 ;;
    *) exit 2 ;;
esac
legacy=f70c1a52cd3db6d01c80358def8da8bcb4c38b25
split=22678c1a8b8888e73a700334c37f5095545cfbc0
# Insist that the only change in the contraction estimator is the snapshot lookup.
cmp <(git -C "$repo" show "$legacy:provenance/tools/peak_shell_contraction.py") \
    <(git -C "$repo" show "$split:provenance/tools/peak_shell_contraction.py" | \
      sed -e '/^        from peak_density_growth import snapshot_number$/d' \
          -e '/^        index = snapshot_number(site, m, step, index)$/d')
cmp <(show tools/peak_shell_contraction.py) <(git -C "$repo" show "$split:provenance/tools/peak_shell_contraction.py")
p=peak_contraction_resolution_1792216
(cd "$base/analysis/$p"
 grep -Fxq CONTRACTION_PILOT_MEASURED COMPLETE
 cmp artifacts.sha256 <(show "results/$p/artifacts.sha256")
 sha256sum --strict --status -c artifacts.sha256)
cp "$base/analysis/$p/summary.json" pilot.json
epoch(){
    local k=$1 mode=$2 site=l_PP id d
    echo "$k" >>epochs.txt
    for id in "$3" "$4";do
        d=$base/analysis/peak_shell_contraction_$id
        (cd "$d"
         expected=$legacy
         if [[ $k == 8 ]];then
             grep -Fxq "CONTRAST_TERMS_VERIFIED $site early" COMPLETE
             expected=077b2ef8bd9e9395e0a13290b5e28a4b73111db6
         else
             grep -Fxq "SHELL_CONTRACTION_MEASURED $site $mode" COMPLETE
             if [[ $id == 1804276 ]];then
                 [[ $k == 320 && $site == q_PP ]]
                 expected=fc8b7cf427b65a3dc8eec48df539e73946e168d1
                 grep -Fxq "q peak_qpp_segment_1797577" sources.txt
                 grep -Fxq "l peak_qpp_lsegment_1797593" sources.txt
                 grep -Fxq "n peak_n320_Hw7fIEZA" sources.txt
                 sha256sum --strict --status -c inputs.sha256 qpp_route.sha256
             fi
             if [[ $id == 1798970 ]];then
                 [[ $k == 320 && $site == l_PP ]]
                 expected=$split
                 grep -Fxq 'q peak_split_1796621' sources.txt
                 grep -Fxq 'l peak_calibrated_lsegment_1798653' sources.txt
                 grep -Fxq 'n peak_n320_12Wx2VMm' sources.txt
                 read -r path number rest <q_route.txt
                 [[ $path == "$base/runs/peak_split_1796621" && $number == 00004 ]]
                 grep -q '  q_route.txt$' inputs.sha256
                 sha256sum --strict --status -c inputs.sha256
             fi
         fi
         grep -Fxq "$expected" revision.txt
         cmp peak_shell_contraction.py <(git -C "$repo" show "$expected:provenance/tools/peak_shell_contraction.py")
         sha256sum --strict --status -c artifacts.sha256)
        sha256sum "$d"/{artifacts.sha256,summary.json} >>inputs.sha256
        cp "$d/summary.json" "${k}_$site.json"
        site=q_PP
    done
}
epoch 8 early 1792212 1792213
if [[ $2 != 8 ]];then epoch 160 late 1792222 1792223;fi
if [[ $2 == 320 ]];then epoch 320 320 "$l320" "$q320";fi
test "$(tail -1 epochs.txt)" = "$2"
/home/kjhan/miniconda3/bin/python -IsB audit.py >summary.json
sha256sum --strict --status -c inputs.sha256
if [[ $2 == 160 ]];then
    cmp summary.json <(show results/peak_shell_offset_1792234/summary.json)
fi
sha256sum job.sbatch revision.txt epochs.txt audit.py inputs.sha256 *.json >artifacts.sha256
echo "SHELL_OFFSETS_VERIFIED $2" >COMPLETE
