#!/bin/bash
#SBATCH --job-name=rar-g451-l128-compare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l128_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l128_%j.err
# Read-only particle, field and timing checks at steps 572 and 576.
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[a-f0-9]{40}$ && ( $mode == input || $mode == paired ) ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_l128.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_l128_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$mode" >mode.txt
src=$base/runs/g451_extend_l_1804770
pack=$base/analysis/g451_repack_1896533
test -e "$src/COMPLETE"
echo "5c2670baf65b6bb1b55685ed5bfd46622b6cc91100ddc68adafaae4f9f4ed632  $src/checkpoint.sha256" >parents.sha256
grep -Fxq 'G451_EXTENDED_VERIFIED l' "$src/COMPLETE"
for f in g451_l4_check g451_q4_cells g451_scale g451_hilbert g451_repack zoom_resume; do
    show "provenance/tools/$f.py" >"$f.py"
done
for f in check_grafic_zoom_reader check_qumond_cosmo_step;do show "tests/$f.py" >"$f.py";done
show patch/cuRamses/hilbert.f90 >hilbert.f90
extra=()
if [[ $mode == input ]];then
    [[ $# == 2 ]]
    run=$base/runs/g451_scale_l_hNtrn6di
    grep -Fxq 'G451_REPACK_VERIFIED_l_128' "$pack/COMPLETE"
    grep -Fxq 1896551 "$run/claimed/jobid"
    grep -Fxq 149d12f5ae3cf2057f05f94182ab8a50729980d9 "$run/revision.txt"
    test -s "$run/FAILED"
    test ! -e "$run/COMPLETE"
    test "$run/output_00003/data_00003.h5" -ef "$pack/output_00003/data_00003.h5"
    cmp "$src/ramses_final3d" "$run/ramses_final3d"
    cat >>parents.sha256 <<EOF
d3437764de4a9ca34b2a4217c7808a585eb32b267e5afc78ffe486d08bb86209  $pack/artifacts.sha256
10d21f65e21cfacfcf504898f122a990d59cd146890a57ffb45294c3f177b98c  $pack/checkpoint.sha256
1cdb4bc2628316fa25aa894aca6deddc2cfd86ce3cbaec3fe50d5d6248dbe48b  $run/inputs.sha256
e0508e0a1d1c7fe56601ad64dc8e85113b68652664d262496c6ae920f773b4d4  $run/parents.sha256
032068ab0582ad9b741bab50541a1451744e50517a886e190ce1fe15c375cc2d  $run/logs.sha256
c2c835e32b9e5a1a61d7fce1ec01ad5456c456d2febb17440c87b597a982d9f7  $run/comparison.json
24753102b6ec6ca87cc0e72fa636e25911ab7167978bf82a3cba074ea11854ee  $run/overlap.json
2d21a015deab8932be08c33a6828b8246a8ddccf59d7c44546099a7fda983593  $run/trial.json
3d57c51b6a0b7b3f713d375817ff47ce82252aae872bff4c8acbf0d54a6879cc  $run/baseline.json
fc1b53e380695b776560b5a6225330c3a8aeb0fe46dece89f9fff706c7e43d72  $base/logs/g451_scale_1896551.err
EOF
    sha256sum --strict --status -c parents.sha256
    (cd "$run"; sha256sum --strict --status -c inputs.sha256 parents.sha256 logs.sha256)
    for path in "$src" "$pack";do
        (cd "$path"; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    done
    ln -s "$src" 8
    ln -s "$pack" 128
    ln -s "$run" original
    ln -s 128/output_00003 .
    ln -s original/rank_0.log .
    cp "$run"/{reference.txt,layout.json} .
    cp "$run/comparison.json" reported.json
    ids=1896551,1896315
    extra=(layout.json reference.txt reported.json)
else
    [[ $# == 6 && $4 != "$6" ]]
    ids=$4,$6
    shift 2
    for n in 8 128; do
        path=$1; id=$2; shift 2
        [[ $path == "$base"/runs/g451_l4_${n}_???????? && $id =~ ^[0-9]+$ ]]
        test "$path" = "$(realpath "$path")"
        grep -Fxq "$id" "$path/claimed/jobid"
        grep -Fxq "G451_L4_MEASURED_$n" "$path/COMPLETE"
        test ! -e "$path/FAILED"
        grep -Fxq "$rev" "$path/revision.txt"
        cmp "$path/job.sbatch" <(show provenance/tools/g451_l4.sbatch)
        test "$src/output_00003" -ef "$path/output_00003"
        (cd "$path";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256 logs.sha256 raw.sha256)
        sha256sum "$path"/{artifacts.sha256,logs.sha256,raw.sha256} >>parents.sha256
        ln -s "$path" "$n"
    done
    cmp 8/effective.nml 128/effective.nml
    cmp 8/ramses_final3d 128/ramses_final3d
    cmp <(grep '^RAR_' 8/runtime.txt|grep -v '^RAR_HDF5_PRESERVE_HILBERT=') \
        <(grep '^RAR_' 128/runtime.txt|grep -v '^RAR_HDF5_PRESERVE_HILBERT=')
    grep -Fxq RAR_HDF5_PRESERVE_HILBERT=1 8/runtime.txt
    grep -Fxq RAR_HDF5_PRESERVE_HILBERT=0 128/runtime.txt
fi
sha256sum --strict --status -c parents.sha256
sacct --units=K -P -j "$ids" -o JobID,State,ExitCode,Submit,Start,End,ElapsedRaw,AllocCPUS,NTasks,MaxRSS,ReqMem,NodeList >slurm.psv
sha256sum revision.txt job.sbatch parents.sha256 mode.txt slurm.psv *.py hilbert.f90 "${extra[@]}" >inputs.sha256
python=/home/kjhan/miniconda3/bin/python
if [[ "$mode" == input ]];then
    grep -q '^1896551|FAILED|1:0|' slurm.psv
    grep -q '^1896551\.0|COMPLETED|0:0|' slurm.psv
    "$python" -sB g451_scale.py check
    "$python" -sB g451_scale.py compare
    "$python" -sB zoom_resume.py compare l "$src" output_00003/data_00003.h5 >overlap.json
    for key in overlap baseline trial;do cmp "$key.json" "original/$key.json";done
    "$python" -sB - <<'PY'
from g451_scale import read
a, b = read('reported.json'), read('comparison.json')
visits = b.pop('particle_list_visits')
assert visits['column'] == 29 and visits['live_repeats'] == 0
assert a.pop('inventory_violations') == [
    dict(step=i, column=29, original=x, value=y) for i, (x,y) in
    enumerate(zip(visits['original'], visits['trial'], strict=True), start=572)]
assert b.pop('inventory_violations') == [] and a == b
PY
fi
"$python" -sB - "$mode" <<'PY'
import sys
from g451_l4_check import main
main(sys.argv[1]=='input', (8,128))
PY
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum revision.txt job.sbatch inputs.sha256 parents.sha256 mode.txt slurm.psv *.json >artifacts.sha256
echo "G451_L128_VERIFIED_$mode" >COMPLETE
