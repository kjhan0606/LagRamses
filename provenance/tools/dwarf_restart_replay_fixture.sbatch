#!/bin/bash
#SBATCH --job-name=rar-dwarf-replay-fixture
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_restart_replay_fixture_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_restart_replay_fixture_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_restart_replay_fixture.sbatch")
out=$base/analysis/dwarf_restart_replay_fixture_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/dwarf_restart_replay_compare.py" > compare.py
gate=$base/runs/dwarf_route_gate_1774122
parent=$base/runs/dwarf_z0_1756863
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -IsB compare.py "$gate/checkpoint.json" "$parent/run.log" "$gate/run.log" > comparison.json
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB - "$gate/gate.json" <<'PY'
import json,math,sys
a=json.load(open('comparison.json')); b=json.load(open(sys.argv[1]))
assert a['checkpoint_step']==b['checkpoint_step'] and a['compared_step']==b['checkpoint_step']+1
assert math.isclose(a['reference']['aexp'],b['reference_a'],rel_tol=0,abs_tol=0)
assert math.isclose(a['replay']['aexp'],b['restored_a'],rel_tol=0,abs_tol=0)
assert [a['reference']['potential'],a['reference']['kinetic']]==b['reference_energy']
assert [a['replay']['potential'],a['replay']['kinetic']]==b['restored_energy']
PY
sha256sum job.sbatch revision.txt compare.py "$gate/checkpoint.json" "$gate/gate.json" > inputs.sha256
sha256sum inputs.sha256 comparison.json > artifacts.sha256
echo DWARF_RESTART_COMPARISON_FIXTURE_VERIFIED > COMPLETE
