#!/bin/bash
#SBATCH --job-name=rar-l13-gravity
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_gravity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_gravity_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
mode=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_pilot_gravity.sbatch")
out=$base/analysis/peak_pilot_gravity_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode" > mode.txt
for p in provenance/tools/qumond_g434_sources tests/check_grafic_zoom_reader tests/check_qumond_cosmo_step;do
    git -C "$repo" show "$rev:$p.py" > "${p##*/}.py"
done
if [[ $mode == replay ]];then
    q=qumond_g434_adaptive_1764143_1764313/1764143
    n=g434_newton_gravity_control_1764987
    git -C "$repo" show "$rev:provenance/results/$n/comparison.json" > expected.json
    for key in q n;do
        git -C "$repo" show "$rev:provenance/results/${!key}/summary.json" > "$key.json"
    done
    sha256sum expected.json > inputs.sha256
elif [[ $mode == pilot || $mode == compact ]];then
    if [[ $mode == compact ]];then
        level=14; seed=1775743; qid=${3:?QUMOND job ID}; nid=${4:?Newtonian job ID}
    else
        level=13; seed=1775518; qid=1775560; nid=1775642
    fi
    for key in q n;do
        dir=$base/runs/peak_pilot_l${level}_${seed}_$key
        id=${key}id
        grep -Fxq "${!id}" "$dir/jobid.txt"
        (cd "$dir";grep -Fxq "L${level}_FIRST_STEP_VERIFIED $key" COMPLETE
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256
         test -z "$(find . -maxdepth 1 ! -name output_policy.txt \( -name 'output_*' -o -name 'backup_*' \) -print -quit)")
        cp "$dir/summary.json" "$key.json"
        cp "$dir/effective.nml" "$key.nml"
        grep -E '  (ramses_final3d|ic[0-9]+/ic_.*|ssp/.*|registration.json)$' "$dir/inputs.sha256" > "$key.sha256"
        grep -q '  ramses_final3d$' "$key.sha256"
        test "$(grep -c '  ic[0-9]*/ic_' "$key.sha256")" -eq "$((9*(level-7)))"
        sha256sum "$dir"/{inputs.sha256,artifacts.sha256,jobid.txt,job.sbatch,revision.txt} "$key.sha256" "$key.nml" >> inputs.sha256
    done
    if [[ $mode == compact ]];then
        cmp "$base/runs/peak_pilot_l14_1775743_q/job.sbatch" "$base/runs/peak_pilot_l14_1775743_n/job.sbatch"
    fi
    cmp q.sha256 n.sha256
    grep -Fxq ' use_mond=.true.' q.nml
    cmp n.nml <(sed 's/^ use_mond=.true.$/ use_mond=.false./' q.nml)
else
    exit 2
fi
sha256sum mode.txt *.py n.json q.json >> inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
"$py" -sB qumond_g434_sources.py compare-gravity n.json q.json > comparison.json
"$py" -sB - "$mode" <<'PY' > summary.json
import json,sys,math
from pathlib import Path
def read(name):
    return json.loads(Path(name+".json").read_text())
c,n,q = map(read,("comparison","n","q"))
if sys.argv[1]=="replay":
    assert c==read("expected")
else:
    assert n["completed_steps"]==q["completed_steps"]==1
for a in (n,q):
    assert a["leaves"]==a["final_leaves"] and not a["regrids"]
    assert not a["stars"] and not a["sinks"]
    assert all(0 < f < math.inf for f in a["rms_force"])
    assert all(abs(r)<=1.e-9 for pair in a["relative_residuals"] for r in pair)
    assert 0<a["final_gas_energy"]<math.inf
assert len(q["rms_force"])==len(n["rms_force"])
print(json.dumps(dict(steps=q["completed_steps"],leaves=q["leaves"],
    a_final=c["final_scale_factor"],initial_ratio=c["initial_force_ratio"],
    final_ratio=c["final_force_ratio"],relative_gas_energy=q["final_gas_energy"]/n["final_gas_energy"]-1,
    relative_gas_mass=q["gas_mass"]/n["gas_mass"]-1),indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt mode.txt n.json q.json comparison.json summary.json > artifacts.sha256
echo "GRAVITY_PAIR_VERIFIED $mode" > COMPLETE
