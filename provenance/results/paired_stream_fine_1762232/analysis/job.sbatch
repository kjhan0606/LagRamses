#!/bin/bash
#SBATCH --job-name=rar-wave-common
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_factorial_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_factorial_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_stream_factorial.sbatch")
mode=${2:?common or fine}
[[ "$mode" == common || "$mode" == fine ]]
src=$base/analysis/paired_stream_growth_1761747
w=$base/analysis/paired_stream_waves_1761755
out=$base/analysis/paired_stream_${mode}_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode" > mode.txt
(cd "$src";echo 'f272e9f410af093758f2f1e3776df7eeb4380a9083b6b9b951bdf209b55853a3  artifacts.sha256' |sha256sum --status -c
 sha256sum --status -c inputs.sha256 artifacts.sha256 parents.sha256)
(cd "$w";echo '1736a28e3a3b221a04b8fad71bd8e582d50fa775d00ef6d70089cafdcf243029  artifacts.sha256'|sha256sum --status -c
 sha256sum --status -c inputs.sha256 artifacts.sha256 parents.sha256)
mkdir replay
git -C "$repo" show "$rev:provenance/tools/paired_stream_factorial.py" > replay/paired_stream_factorial.py
cmp "$src/replay/paired_stream_measure.py" "$w/replay/paired_stream_measure.py"
cp "$src"/replay/*.{npz,json,py} replay/
sha256sum "$w/artifacts.sha256" "$src/artifacts.sha256" > parents.sha256
if [[ $mode == common ]];then
    cp "$w"/replay/*.{npz,json} "$w"/replay/paired_shock_*.py replay/
elif (( $# == 4 ));then
    # Only the n2 comparator failed after completion of the 68-step gas
    # runs. The original logs and failure markers remain read-only.
    fine=$base/runs/paired_stream_fine_1761800
    (cd "$fine"
     echo '2b2e84524ae16c9399b9d0a388bfda28c66f6894051b1e0f0799b76d07832f7c  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 parents.sha256
     grep -Fxq 356ce7e25512b4d3afd1587a8a0cf65d8bfef849 revision.txt)
    sha256sum "$fine"/{stage,parents}.sha256 >> parents.sha256
    for gas in newtonian qumond;do
        if [[ $gas == newtonian ]]; then id=$3;else id=$4;fi
        [[ $id =~ ^[0-9]+$ ]]
        recovered=$base/analysis/paired_stream_reaudit_$id
        (cd "$recovered"
         grep -Fxq STREAM_PAIR_REVERIFIED COMPLETE
         grep -Fxq "$gas" branch.txt
         grep -Fxq 77935688eaed05412124754c45edf2ac06e1925a revision.txt
         test "$(readlink -e n68/run)" = "$fine/mc/$gas/n68/run"
         sha256sum --status -c artifacts.sha256 parents.sha256 inputs.sha256
         cmp n2/audit.json "$fine/mc/$gas/n2/audit.json")
        (cd "$fine"
         grep -Fxq STREAM_PAIR_VERIFIED "mc/$gas/n2/COMPLETE"
         sha256sum --status -c mc/"$gas"/n2/{inputs,raw,artifacts}.sha256 mc/"$gas"/n68/{inputs,raw}.sha256)
        sha256sum "$recovered"/{artifacts,parents}.sha256 "$recovered/n68/density.npz" >> parents.sha256
        cp "$recovered/n68/density.npz" "replay/fine_$gas.npz"
    done
else
    test "$#" -eq 2
    fine=/gpfs/kjhan/RAR_QUMOND/runs/paired_stream_fine_1761800
    (cd "$fine"
     echo '2b2e84524ae16c9399b9d0a388bfda28c66f6894051b1e0f0799b76d07832f7c  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 parents.sha256
     grep -Fxq 356ce7e25512b4d3afd1587a8a0cf65d8bfef849 revision.txt
     for p in mc/{newtonian,qumond}/n{2,68};do
         grep -Fxq STREAM_PAIR_VERIFIED "$p/COMPLETE"
         grep -Fxq 356ce7e25512b4d3afd1587a8a0cf65d8bfef849 "$p/revision.txt"
         sha256sum --status -c "$p"/{inputs,artifacts,raw}.sha256
     done)
    sha256sum "$fine"/{stage.sha256,mc/*/n*/artifacts.sha256} >> parents.sha256
    for gas in newtonian qumond;do
        cp "$fine/mc/$gas/n68/density.npz" "replay/fine_$gas.npz"
    done
fi
sha256sum job.sbatch revision.txt mode.txt parents.sha256 replay/* > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$PWD/mpl"
unset PYTHONPATH LD_LIBRARY_PATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
(cd replay
 "$py" -Bs paired_stream_measure.py growth > ../replay.txt
 for t in growth thermal;do cmp "$t.csv" "$src/replay/$t.csv";done
 if [[ $mode == common ]];then
    "$py" -Bs paired_stream_measure.py waves >> ../replay.txt
    for t in waves cdm;do cmp "$t.csv" "$w/replay/$t.csv";done
    "$py" -Bs paired_stream_factorial.py
 else
    "$py" -Bs paired_stream_factorial.py --fine
 fi
) |tee report.txt
sha256sum --status -c parents.sha256 inputs.sha256
sha256sum inputs.sha256 report.txt replay.txt replay/*.csv > artifacts.sha256
echo STREAM_REPLAYED > COMPLETE
