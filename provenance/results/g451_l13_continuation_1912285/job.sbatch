#!/bin/bash
#SBATCH --job-name=rar-g451-l13-plan-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_plan_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_plan_check_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_l13_plan_check_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_l13_continue.py g451_resources.py zoom_epoch.py peak_qpp_p3_epoch.py g451_first_step.sbatch g451_l13_continue.sbatch; do
    git -C "$repo" show "$rev:provenance/tools/$f" >"$f"
done
bash -n g451_first_step.sbatch
bash -n g451_l13_continue.sbatch
sacct -P --units=K -j 1801736,1801737,1801900,1801899 -o \
    JobID,AllocCPUS,NTasks,MaxRSS,State,ExitCode,ElapsedRaw >accounting.psv
cat >verify.py <<'PY'
"""Replay the G451 L12 timing calibration and test the L13 dispatch arguments."""
import json
import math
from pathlib import Path
import shutil
from unittest.mock import patch

import g451_l13_continue as driver

observed_runs = driver.RUNS
observed_base = driver.BASE
driver.BASE = Path.cwd() / "replay"
driver.RUNS = driver.BASE / "runs"
driver.RUNS.mkdir(parents=True)
(driver.BASE / "analysis").mkdir()
control = "analysis/zoom_first_mass_1801836"
(driver.BASE / control).symlink_to(observed_base / control, target_is_directory=True)
table = driver.read_accounting("accounting.psv")
fixture_jobs = dict(l="900010", q="900020")
plans = {}
countercases = {}
for model, (first, epoch, tasks) in driver.L12.items():
    older = observed_runs / f"g451_first_{model}_{first}"
    upper = observed_runs / f"g451_epoch_{model}_{epoch}"
    assert (older / "COMPLETE").read_text().strip() == f"G451_INITIAL_STEP_VERIFIED {model}"
    assert (upper / "COMPLETE").read_text().strip() == f"G451_EPOCH_VERIFIED {model}"
    (driver.RUNS / older.name).symlink_to(older, target_is_directory=True)
    (driver.RUNS / upper.name).symlink_to(upper, target_is_directory=True)
    fake = fixture_jobs[model]
    folder = driver.RUNS / f"g451_first_{model}_{fake}"
    folder.mkdir()
    shutil.copyfile(older / "rank_0.log", folder / "rank_0.log")
    starting = json.loads((older / "summary.json").read_text())
    starting.update(finest_ic_level=13, final_aexp=driver.first_step_a(folder / "rank_0.log", model))
    (folder / "summary.json").write_text(json.dumps(starting))
    ranks = str(driver.L13[model][0])
    table[fake] = dict(table[first], AllocCPUS=ranks)
    table[fake + ".0"] = dict(table[first + ".0"], NTasks=ranks, AllocCPUS=ranks)
    row = driver.sizing(model, fake, table)
    measured = driver.mpi_accounting(table, epoch, tasks)
    assert row["estimated_hours"] == measured["elapsed_s"] / 3600
    assert row["estimated_dump_bytes"] == json.loads((upper / "summary.json").read_text())["checkpoint_bytes"]
    assert row["passes_time"] and row["passes_memory"] and row["dumps"] == 1 and row["backups"] == 0
    plans[model] = row
    table[fake + ".0"]["ElapsedRaw"] = str(10 * int(table[fake + ".0"]["ElapsedRaw"]))
    table[fake + ".0"]["MaxRSS"] = f"{80 * 1024**2}K"
    too_large = driver.sizing(model, fake, table)
    assert not too_large["passes_time"] and not too_large["passes_memory"]
    countercases[model] = too_large

with patch.object(driver.subprocess, "check_output", side_effect=["", "900011\n", "900021\n"]) as slurm:
    submitted = driver.submit("b" * 40, "900030", "900040", fixture_jobs, plans)
assert submitted == {"l": "900011", "q": "900021"}
calls = [args.args[0] for args in slurm.call_args_list[1:]]
for model, command in zip(driver.L13, calls, strict=True):
    assert "--dependency=afterok:900030" in command and "--kill-on-invalid-dep=yes" in command
    assert all(not option.startswith(("--nodes", "--exclusive")) for option in command)
    assert f"--ntasks={plans[model]['requested_ranks']}" in command
    assert f"--mem={plans[model]['requested_node_gib']}G" in command
    assert command[-6:] == [model, "g451", "900040", "l13_epoch", "900010", "900020"]

with patch.object(driver.subprocess, "check_output", return_value="900011\n") as slurm:
    try:
        driver.submit("b" * 40, "900030", "900040", fixture_jobs, plans)
    except ValueError as problem:
        assert "already in the queue" in str(problem)
    else:
        raise AssertionError("Duplicate submission accepted")
    assert slurm.call_count == 1

result = dict(scope="Measured L12 accounting, L13 first-step and Slurm fixtures.",
              replay=plans, rejected_costs=countercases, submission= calls)
print(json.dumps(result, indent=2, allow_nan=False))
PY
/home/kjhan/miniconda3/bin/python -sB verify.py >verification.json
sha256sum job.sbatch revision.txt accounting.psv verification.json *.py g451*sbatch >artifacts.sha256
echo G451_L13_CONTINUATION_CHECK_VERIFIED >COMPLETE
