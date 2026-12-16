#!/bin/bash
#SBATCH --job-name=rar-wave-score
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_measure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_measure_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_stream_measure.sbatch")
mode=${2:?waves or growth}
[[ "$mode" == waves || "$mode" == growth ]]
out=$base/analysis/paired_stream_${mode}_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode" > mode.txt
mkdir replay
git -C "$repo" archive "$rev" -- 'provenance/tools/paired*.py' tests/qumond_parent_force.py |tar xf -
tools=$out/provenance/tools
cp "$tools"/paired_stream_measure.py replay/
runs=$base/runs
if [[ $mode == waves ]];then
    cp "$tools"/paired_shock_{compare,profile}.py replay/
    src=$runs/paired_stream_planes_1761627
    (cd "$src";echo 'c51b23a3ed14289501d61095f5870d50318ac3e68aee43e0e33de140a1ebb016  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 parents.sha256 fields.sha256)
    sha256sum "$src/stage.sha256" > parents.sha256
    while read -r slot name lev box kind beta;do
        p=$runs/paired_stream_resume_1761652_$slot
        g=group$slot
        (cd "$p";grep -Fxq RAR_STREAM_GROUP_VERIFIED "$g/COMPLETE"
         grep -Fxq 72b3c53be45dbd1ead216e8a6fcc1b176535976d "$g/revision.txt"
         grep -Fq '1761652 ' "$g/allocation.txt"
         sha256sum --status -c "$g/inputs.sha256"
         for n in 2 240;do
            (cd "$name/n$n";grep -Fxq VERIFIED COMPLETE
             sha256sum --status -c artifacts.sha256
             if test -f original.sha256;then sha256sum --status -c original.sha256;fi)
         done)
        sha256sum "$p/$g/inputs.sha256" "$p/$name"/n{2,240}/artifacts.sha256 >> parents.sha256
        cp "$p/$name/n240/transport.npz" "replay/$name.npz"
    done < "$src/cases.txt"
    test "$(ls replay/*.npz|wc -l)" = 14
    live=$runs/paired_stream_cdm_dadc5e2046ba
    prior=$runs/paired_interp_e8552f1b74cf
    for path in "$live" "$prior";do
        (cd "$path";sha256sum --status -c stage.sha256 parents.sha256)
        sha256sum "$path/stage.sha256" >> parents.sha256
    done
    echo '9e31d60e1da5bab13f040cb2d622d30b76aeba7abc2d0a5b3ef3c165126e7daa  '"$live/stage.sha256"|sha256sum --status -c
    echo '17fdf30d7d09b4f30584407e00e8cda284a80eb79120ca1c54fe82d01d632204  '"$prior/stage.sha256"|sha256sum --status -c
    for p in "$live"/{llf,hllc,mc} "$prior/unit1";do
        (cd "$(dirname "$p")";sha256sum --status -c "$p/outputs.sha256" "$p/inputs.sha256")
        (cd "$p/n60";sha256sum --status -c artifacts.sha256)
        sha256sum "$p"/{inputs.sha256,n60/artifacts.sha256} >> parents.sha256
    done
    cmp "$live/llf/n60/run/gas_base.bin" "$prior/unit1/n60/run/gas_base.bin"
    cmp "$live/llf/n60/run/entropy.bin" "$prior/unit1/n60/run/entropy.bin"
else
    src=/gpfs/kjhan/RAR_QUMOND/runs/paired_stream_pair_1760792_7c7c4124
    (cd "$src"
     echo 'e5d26131bd9990b0f199c6a50b001362e514b299934f82a891337c0376e08bdc  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 parents.sha256
     grep -Fxq 7c7c4124ec3e16336a7dd38c4c336775aad39fdd revision.txt
     for f in */*/n*;do
        grep -Fxq STREAM_PAIR_VERIFIED "$f/COMPLETE"
        sha256sum --status -c "$f"/{inputs,artifacts,raw}.sha256
     done)
    sha256sum "$src"/{stage.sha256,*/*/n*/artifacts.sha256} > parents.sha256
    (cd "$runs"
     sha256sum --status -c <<'REF'
6156813ae0d25eab2aba68141dc7509970cbf49883ad4f758eeec405be2f9b45  paired_fft128_1760865_9af5bb17/qumond/density.npz
104fd4f0b0010a6d33b79a7247d605108855a67d7e70a31ead4b5ee8e48cfff4  paired_fft128_1760865_9af5bb17/newtonian/density.npz
7c7986ba81585a2c1f94a6af29d4cac9b87afed4f359107459a3febd0a437ecb  paired_fft_1760792_b5f44214/qumond/density.npz
9182355a6cdb095c8a7c186cba4eadf9b00623d8f9387e7a696804e466389acd  paired_fft_1760792_b5f44214/newtonian/density.npz
REF
    )
    sha256sum "$runs"/{paired_fft128_1760865_9af5bb17,paired_fft_1760792_b5f44214}/{newtonian,qumond}/density.npz >> parents.sha256
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
"$py" -Bs -c 'import sys,numpy,scipy,matplotlib;print(sys.version,numpy.__version__,scipy.__version__,matplotlib.__version__)' > versions.txt
(cd replay; PYTHONPATH="$out/tests" "$py" -Bs "$tools/paired_stream_export.py" "$mode" "$runs")
sha256sum job.sbatch mode.txt revision.txt parents.sha256 replay/* "$tools"/paired_stream_export.py > inputs.sha256
(cd replay;"$py" -Bs paired_stream_measure.py "$mode")|tee report.txt
sha256sum --status -c parents.sha256 inputs.sha256
sha256sum inputs.sha256 report.txt versions.txt replay/*.csv > artifacts.sha256
echo STREAM_MEASURED > COMPLETE
