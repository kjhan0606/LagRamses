#!/bin/bash
#SBATCH --job-name=rar-l13-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_peak_l13_reaudit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_peak_l13_reaudit_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/lcdm_peak_l13_reaudit.sbatch")
source_dir=$base/runs/lcdm_peak_l13_gate_1772687
root=$base/analysis/lcdm_peak_l13_reaudit_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$rev" > revision.txt
(cd "$source_dir"
 sha256sum --strict --status -c inputs.sha256
 grep -Fxq 14dd979a67368a23a7b1e731975aa41fe7baa732 executable_revision.txt
 test "$(du -sb . | cut -f1)" -lt 8589934592
 test -z "$(find . -maxdepth 1 \( -name 'output_[0-9]*' -o -name 'backup_[0-9]*' \) -print -quit)")
ln -s "$source_dir"/{ic[0-9]*,matched.json,run.log,sink_tree_audit_rank*.txt,inputs.sha256,effective.nml,output_policy.txt} .
sha256sum run.log inputs.sha256 effective.nml matched.json sink_tree_audit_rank*.txt > original.sha256
for name in lcdm_peak_l13_gate lcdm_g434_trace_density lcdm_g434_metal_layout lcdm_g434_metal_pair g434_sink_tree_summary; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
py=/home/kjhan/miniconda3/bin/python3
for marker in 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'Run completed'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'failed to converge|NaN/Inf detected|MPI_ABORT|ERROR:|FATAL:' run.log; then exit 1; fi
grep -Eq 'Main step=[[:space:]]*1 ' run.log
grep -Fq RAR_SINK_TREE_APPEND_REBUILD_V1 run.log
total=$(env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_l13_gate.py audit)
env -u LD_LIBRARY_PATH "$py" -B g434_sink_tree_summary.py . --ranks 8 --expected-cdm "$total" > tree_summary.json
sha256sum --strict --status -c original.sha256
sha256sum job.sbatch revision.txt original.sha256 summary.json tree_summary.json effective.nml output_policy.txt > artifacts.sha256
echo LCDM_PEAK_L13_REAUDIT_VERIFIED > COMPLETE
