#!/bin/bash
#SBATCH --job-name=rar-g451-q128-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=12G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q128_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q128_%j.err
# Read prepared inputs or completed logs. Never release a production run.
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONHOME PYTHONPATH LD_LIBRARY_PATH PYTHONOPTIMIZE
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ && ( $mode == input || $mode == terminal ) ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_q128.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_q128_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
echo "$mode" >mode.txt
cp "$0" job.sbatch
prior=$base/runs/g451_extend_q_1804769
reference=$base/runs/g451_step621_q_1804835
pack=$base/analysis/g451_repack_1896534
run=$base/runs/g451_scale_q_JHWEUdUQ
grep -Fxq 'G451_REPACK_VERIFIED_q_128' "$pack/COMPLETE"
grep -Fxq 'G451_STEP621_VERIFIED q' "$reference/COMPLETE"
grep -Fxq 'q 128 6144 1896534 1804769 1804835' "$run/run.txt"
test "$reference/output_00003/data_00003.h5" -ef "$prior/output_00003/data_00003.h5"
test "$run/output_00003/data_00003.h5" -ef "$pack/output_00003/data_00003.h5"
cat >parents.sha256 <<EOF
57adfad42bba8d9ee6fc905bb11234d35a8b194f4abbaee25ac31c074afa1f6f  $prior/rank_0.log
7f10f71d06ae1384059b60abf6040cf614aca74aa666f70279e2e33d969ee795  $prior/checkpoint.sha256
82f464fcb6426a31b9f88a61463b304ae7231972e16df89b03c631d8c5b9fe7e  $reference/rank_0.log
414da8aea8fe984fe524df2dcfab88d3926972aa08de26fdb75db57978261476  $run/inputs.sha256
87f81fd010f6c8ddcc68a394af7cc6edb6debbacbc418c425e6cc4f9c0e00baf  $run/parents.sha256
b836a89dfb1759a10d7f4bc4ad7ac5a600c2758c61ea411abfb30ac76a361165  $pack/checkpoint.sha256
48389eb736bb761c5aed0e01fb45f75a4ca4cf43296ecb6f09c05b829f79b561  $pack/artifacts.sha256
EOF
sha256sum --strict --status -c parents.sha256
(cd "$run"; sha256sum --strict --status -c inputs.sha256 parents.sha256)
cmp "$reference/ramses_final3d" "$run/ramses_final3d"
for f in g451_q480 g451_q4_cells g451_repack g451_hilbert g451_scale zoom_resume; do
    show "provenance/tools/$f.py" >"$f.py"
done
show patch/cuRamses/hilbert.f90 >hilbert.f90
for f in check_qumond_cosmo_step check_grafic_zoom_reader; do show "tests/$f.py" >"$f.py"; done
ln -s "$prior" parent
ln -s "$reference" reference
ln -s "$run" staged
if [[ $mode == input ]]; then
    [[ $# == 2 ]]
    id=1895771
    ranks=64
    test_case=$base/analysis/g451_q480_1898581
    trial=$base/runs/g451_scale_q_Gh19waFr
    echo "2ee9680534f9fdcc4bd5cdb40e8dabfeddb654fe442f75facd536bdd050b51f3  $test_case/artifacts.sha256" >>parents.sha256
    (cd "$test_case"; sha256sum --strict --status -c artifacts.sha256 parents.sha256)
    for path in "$prior" "$pack"; do
        (cd "$path"; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    done
    cmp "$trial"/reference.txt "$run"/reference.txt
    cmp "$trial"/effective.nml "$run"/effective.nml
else
    [[ $# == 3 && $3 =~ ^[0-9]+$ ]]
    id=1896552
    ranks=128
    trial=$run
    pre=$base/analysis/g451_q128_$3
    grep -Fxq 'G451_Q128_DIAGNOSED_input' "$pre/COMPLETE"
    grep -Fxq "$rev" "$pre/revision.txt"
    (cd "$pre"; sha256sum --strict --status -c artifacts.sha256)
    cmp parents.sha256 <(head -n7 "$pre"/parents.sha256)
    sha256sum "$pre"/artifacts.sha256 >>parents.sha256
    # Job 1896552 verified the checkpoint digest before and after the MPI step.
    sha256sum "$trial/overlap.json" >>parents.sha256
fi
grep -Fxq "$id" "$trial/claimed/jobid"
(cd "$trial"; sha256sum --strict --status -c logs.sha256 inputs.sha256 parents.sha256)
sha256sum "$trial"/{logs.sha256,inputs.sha256,parents.sha256,comparison.json,trial.json,baseline.json} >>parents.sha256
sha256sum --strict --status -c parents.sha256
ln -s "$trial" trial
cp "$trial"/{comparison,trial,baseline}.json .
sacct -P --units=K -j "$id" -o JobID,State,ExitCode,AllocCPUS,NTasks,MaxRSS,ElapsedRaw >accounting.psv
grep -Fq "$id.0|COMPLETED|0:0|$ranks|$ranks|" accounting.psv
if [[ -e $trial/COMPLETE ]]; then
    grep -q "^$id|COMPLETED|0:0|" accounting.psv
    grep -Fxq "G451_SCALE_VERIFIED_q_$ranks" "$trial/COMPLETE"
    test ! -e "$trial/FAILED"
    (cd "$trial";sha256sum --strict --status -c artifacts.sha256)
else
    grep -q "^$id|FAILED|1:0|" accounting.psv
    test -s "$trial/FAILED"
fi
sha256sum *.py hilbert.f90 revision.txt mode.txt job.sbatch accounting.psv *.json parents.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB - "$ranks" <<'PY'
from pathlib import Path
import sys
from g451_q480 import audit_input, audit_logs, audit_restart, compare_first_update, read, write
from g451_scale import unpack
import numpy as np

assert __debug__
ranks = int(sys.argv[1])
layout = read('trial/layout.json')
assert layout['model'] == 'q' and layout['ranks'] == ranks
for filename, name, is_reference in (('reference.txt', 'baseline.json', True),
                                     ('rank_0.log', 'trial.json', False)):
    series = unpack(Path('trial', filename).read_text(), layout, is_reference)
    if ranks == 64:
        # The older submission predates the extra wall-time and core-hour record.
        series.pop('cost')
    assert series == read(name)
gas = audit_logs(ranks)
first = audit_restart(ranks)
if ranks == 64:
    # The legacy job stopped at the four-update test, before any first-update check.
    assert not gas['passed'] and not Path('trial/overlap.json').exists()
    x = np.asarray(first['parent'])
    assert compare_first_update(x, x)['passed']
    y = x.copy()
    y[4] *= 2
    assert compare_first_update(x, y)['failed_columns'] == [4]
    for j in (3, 7, 21, 22):
        y = x.copy()
        y[j] *= 2
        try:
            compare_first_update(x, y)
        except AssertionError:
            continue
        raise AssertionError(f'accepted an altered value in column {j}')
    audit_input(Path('reference'), Path('staged'), 128)
else:
    overlap = Path('trial/overlap.json')
    assert first['passed'] == bool(overlap.stat().st_size)
    if first['passed']:
        result = read(overlap)
        assert result['model'] == 'q' and result['step'] == 480
    assert Path('trial/COMPLETE').exists() == (gas['passed'] and first['passed'])
write('diagnosis.json', dict(ranks=ranks, original_batch_passed=Path('trial/COMPLETE').exists(),
      four_step_failures=gas['original']['failed_components'],
      first_update_failures=first['failed_columns'], first_update_checked_by_job=(ranks == 128),
      evaluated_input_ranks=128, evolved_mesh_available=False))
PY
if [[ $mode == input ]]; then cmp inventory.json "$test_case/inventory.json"; fi
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum revision.txt job.sbatch mode.txt parents.sha256 inputs.sha256 *.json accounting.psv >artifacts.sha256
echo "G451_Q128_DIAGNOSED_$mode" >COMPLETE
