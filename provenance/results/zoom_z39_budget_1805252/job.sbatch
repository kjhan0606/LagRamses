#!/bin/bash
#SBATCH --job-name=rar-z39-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_z39_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_z39_budget_%j.err
set -Eeuo pipefail
umask 077
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
out=$base/analysis/zoom_z39_budget_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/zoom_z39_budget.sbatch")
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/results/g451_z39_1804886/result.json" >clock_reference.json
for run in g434_first_q_1802014 g451_first_q_1801737 g470_first_q_1801838; do
    sha256sum "$base/runs/$run"/{COMPLETE,effective.nml,rank_0.log} >>inputs.sha256
done
sacct -nPX -j 1803416,1801899,1802164 --format=JobIDRaw,TimelimitRaw,ReqCPUS >allocations.txt
/home/kjhan/miniconda3/bin/python -IsB - "$base" <<'PY'
import json
import math
from pathlib import Path
import re
import sys
from scipy.integrate import quad

base = Path(sys.argv[1])
ref = json.loads(Path("clock_reference.json").read_text())
cap, omega = ref["cap"], ref["omega_m"]
def interval(start_z, end_z):
    # Integral of H0 dt/a^2 for the adopted flat baryon + Lambda background.
    tau, _ = quad(lambda a: 1/math.sqrt(a**3*(omega+(1-omega)*a**3)),
                  1/(start_z+1), 1/(end_z+1), epsabs=1e-11, epsrel=1e-12)
    return math.ceil(tau/cap)

for z, steps in ref["minimum_steps_continuum"].items():
    assert interval(99, int(z)) == steps
limits = {}
for line in Path("allocations.txt").read_text().splitlines():
    job, minutes, ranks = line.split("|")
    assert int(ranks) == 16
    limits[job] = int(minutes)*60
assert set(limits) == {"1803416","1801899","1802164"}
records = []
for name, first, job in [("g434",1802014,"1803416"), ("g451",1801737,"1801899"),
                         ("g470",1801838,"1802164")]:
    run = base/"runs"/f"{name}_first_q_{first}"
    assert (run/"COMPLETE").read_text().strip() == f"{name.upper()}_INITIAL_STEP_VERIFIED q"
    nml = (run/"effective.nml").read_text()
    for field, expected in [("omega_m",omega), ("omega_l",1-omega)]:
        value, = re.findall(rf"(?im)^\s*{field}\s*=\s*([.\d]+)",nml)
        assert math.isclose(float(value),expected,rel_tol=1e-12)
    log = (run/"rank_0.log").read_text()
    seconds, = re.findall(r"Time elapsed since last coarse step:\s*([\d.]+) s",log)
    first_dt, = re.findall(r"Fine step=\s*0\s+t=\s*\S+\s+dt=\s*(\S+)",log)
    assert math.isclose(float(first_dt), cap, rel_tol=1e-10)
    for z in (29,19,9,0):
        n = interval(39,z)
        records.append(dict(target=name, target_z=z, continuum_min_steps=n,
                            wall_limit_hours=limits[job]/3600,
                            maximum_mean_seconds_per_step=limits[job]/n,
                            measured_first_step_seconds=float(seconds),
                            hours_if_first_step_cost_persists=n*float(seconds)/3600))
Path("budget.json").write_text(json.dumps(records,indent=2)+"\n")
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 allocations.txt clock_reference.json budget.json >artifacts.sha256
echo Z39_WALL_BUDGET_CHECKED >COMPLETE
