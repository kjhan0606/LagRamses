#!/bin/bash
#SBATCH --job-name=rar-ledger-redo
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ledger_recheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ledger_recheck_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ledger_recheck.sbatch")
root=$base/analysis/peak_ledger_recheck_$SLURM_JOB_ID
src=$base/runs/peak_ledger_run_1780704
mkdir "$root";cd "$root"
cp "$0" job.sbatch
echo "$rev" > revision.txt
(cd "$src";sha256sum --strict --status -c inputs.sha256)
sha256sum "$src"/{inputs.sha256,run.log,sent.*,owner.*,base_tree_audit_rank*,sink_tree_audit_rank*} > sources.sha256
cp "$src"/{*.py,matched.json,baseline.json,effective.nml} .
ln -s "$src"/{ic8,ic9,ic10,ic11,ic12,ic13,ic14,owner.*,sent.*,base_tree_audit_rank*,sink_tree_audit_rank*} .
git -C "$repo" show "$rev:provenance/tools/peak_ledger_check.py" > check.py
grep -Ev '^(PEAK_EINT_STAGE |PEAK_WORK |AMR_LEDGER )' "$src/run.log" > run.log
grep -E '^(PEAK_EINT_STAGE |PEAK_WORK |AMR_LEDGER )' "$src/run.log" >> run.log
test "$(wc -l < run.log)" = "$(wc -l < "$src/run.log")"
cmp <(LC_ALL=C sort run.log) <(LC_ALL=C sort "$src/run.log")
py=/home/kjhan/miniconda3/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for marker in 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'Run completed'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'failed to converge|NaN/Inf detected|MPI_ABORT|ERROR:|FATAL:' run.log; then exit 1; fi
grep -Eq 'Main step=[[:space:]]*1 ' run.log
grep -Fq RAR_SINK_TREE_APPEND_REBUILD_V1 run.log
total=$(env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_l13_gate.py audit)
env -u LD_LIBRARY_PATH "$py" -B g434_sink_tree_summary.py . --ranks 8 --expected-cdm "$total" > tree_summary.json
mkdir base
for f in base_tree_audit_rank*.txt; do ln -s "../$f" "base/${f/base_tree/sink_tree}"; done
env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_base_tree.py merged > base_summary.json
sha256sum sent.* owner.* > ledger.sha256
env -u LD_LIBRARY_PATH "$py" -IsB check.py > ledger.json
sha256sum --strict --status -c sources.sha256 ledger.sha256
sha256sum sources.sha256 job.sbatch revision.txt effective.nml run.log summary.json ledger.json tree_summary.json base_summary.json ledger.sha256 check.py baseline.json > artifacts.sha256
echo APPLIED_LEDGER_VERIFIED > COMPLETE
