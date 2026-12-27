#!/bin/bash
#SBATCH --job-name=rar-g451-select
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_remap_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_remap_check_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
prior=$base/runs/g451_regrid_ElCtgaDb
rev=${1:?revision}
[[ "$rev" =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_remap_check.sbatch)
out=$base/analysis/g451_remap_check_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
mkdir tools results results/g451_z39_1804886
for f in g451_remap_restart.py g451_resume.sbatch zoom_hydro_runtime.sh \
    zoom_resume.py test_zoom_z29_restart.py; do show "provenance/tools/$f" >"tools/$f"; done
for f in check_grafic_zoom_reader.py check_qumond_cosmo_step.py; do show "tests/$f" >"tools/$f"; done
for m in q l; do
    file=results/g451_z39_1804886/${m}_control.nml
    show "provenance/$file" >"$file"
done
show provenance/results/g451_regrid_1860437/artifacts.sha256 >benchmark.sha256
cmp benchmark.sha256 "$prior/artifacts.sha256"
(cd "$prior"
 grep -Fxq G451_REGRID_VERIFIED COMPLETE
 sha256sum --status --strict -c artifacts.sha256 staged.sha256
 for arm in remap reference; do (cd "$arm"; sha256sum --status --strict -c logs.sha256); done)
sha256sum tools/* results/*/* job.sbatch revision.txt benchmark.sha256 >inputs.sha256
bash -n tools/g451_resume.sbatch
export TMPDIR=$out
python=/home/kjhan/miniconda3/bin/python
"$python" -sB tools/test_zoom_z29_restart.py -v >schedules.log 2>&1
cd tools
"$python" -sB - "$prior" "$base/builds/peak_delta_build_1804913" <<'PY' >../selection.json
import json
from pathlib import Path
import sys
from g451_remap_restart import stage, audit, digest, SWITCHES, TRIAL, REFERENCE
from test_zoom_z29_restart import Redshift29Restart
from zoom_resume import prepare

prior, build = map(Path, sys.argv[1:])
runtime = Path("zoom_hydro_runtime.sh").resolve()
comparison = json.loads((prior/"comparison.json").read_text())
result = {}
for case in ("empty", "stars", "sinks", "past_birth", "wrong_deck", "wrong_epoch",
             "wrong_solver", "wrong_build"):
    fixture = Redshift29Restart()
    fixture.setUp()
    try:
        parent = fixture.parent("q").rename("g451_z39_q_1")
        (parent/"ramses_final3d").symlink_to(prior/("remap" if case=="wrong_solver"
                                          else "reference")/"ramses_final3d")
        Path("zoom_hydro_runtime.sh").symlink_to(runtime)
        summary = parent/"summary.json"
        info = json.loads(summary.read_text())
        info.update(particles=int(case=="stars"), active_stars=int(case=="stars"),
                    cumulative_births=int(case in ("stars", "past_birth")), sinks=int(case=="sinks"))
        summary.write_text(json.dumps(info))
        policy = prepare("q", parent, None, 5, 1/30)
        assert policy["expected_new_dumps"] == 1 and policy["expected_backups"] == 0
        if case == "wrong_deck":
            path = Path("effective.nml")
            path.write_text(path.read_text().replace("noutput=1", "noutput=2"))
        if case == "wrong_epoch":
            info["aexp"] = .026
            summary.write_text(json.dumps(info))
        try:
            chosen = stage(parent, parent if case == "wrong_build" else build)
        except ValueError as e:
            assert case.startswith("wrong_") and not Path("ramses_final3d").exists()
            result[case] = {"rejected":str(e)}
            continue
        assert not case.startswith("wrong_")
        arm = "remap" if case=="empty" else "reference"
        assert chosen["switches"] == (list(SWITCHES) if case=="empty" else [])
        assert chosen["sha256"] == digest(Path("ramses_final3d")) == (TRIAL if case=="empty" else REFERENCE)
        report = audit((prior/arm/"rank_0.log").read_text(), chosen)
        for key in ("iterations", "remaps", "histories_saved", "histories_used",
                    "peak_relative_residual", "peak_fractional_phantom_imbalance"):
            assert report[key] == comparison[arm][key]
        result[case] = dict(arm=arm, sha256=chosen["sha256"], benchmark_log=report)
    finally:
        fixture.doCleanups()
print(json.dumps(result, indent=2, allow_nan=False))
PY
cd "$out"
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 schedules.log selection.json >artifacts.sha256
echo G451_REMAP_CHECK_VERIFIED >COMPLETE
