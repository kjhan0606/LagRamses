#!/bin/bash
#SBATCH --job-name=rar-g434-enclosing-audit
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_enclosing_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_enclosing_audit_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
archive=$base/initial_conditions
source_job=1596136
source=$archive/lcdm_g434_multifluid_l12_enclosing_$source_job
parent=$archive/qumond_lcdm_grafic_z49_n256_1260246
root=$base/analysis/lcdm_g434_enclosing_audit_${SLURM_JOB_ID:?}
revision=${1:?Pass the committed full Git revision}
python=/home/kjhan/miniconda3/bin/python3

test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
cmp -s "$0" <(git -C "$repo" show "$revision:provenance/tools/lcdm_g434_enclosing_postprocess.sbatch")
test -f "$source/FAILED"
test ! -e "$source/COMPLETE"
test "$(cat "$source/source_revision.txt")" = 465a0495c93a48a9c2d730ce8d81384e53543d4c
sacct -n -j "$source_job" -o JobID,State,ExitCode -P |
    awk -F'|' -v step="$source_job.0" '$1==step && $2=="COMPLETED" && $3=="0:0" {ok=1} END {exit !ok}'
(cd "$source" && sha256sum -c inputs.sha256 --status)
sha256sum -c "$source/parent_inputs.sha256" --status
env -u LD_LIBRARY_PATH "$python" - "$source/enclosing_audit.json" <<'PY'
import json
from pathlib import Path
import sys
report = json.loads(Path(sys.argv[1]).read_text())
if report['all_trace_cells_fully_marked'] is not True or report['registered_parent_noise_matches'] is not False:
    raise SystemExit('the source did not fail solely on the strict noise hash')
PY

free_bytes=$(df -B1 "$base" | awk 'END {print $4}')
test "$free_bytes" -ge $((4*1024**3))
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
mkdir "$root/analysis"
cp "$0" "$root/job.sbatch"
cp "$source/enclosing_audit.json" "$root/original_strict_hash_audit.json"
cp "$source/inputs.sha256" "$root/prior_inputs.sha256"
for name in g434 ics 200 music.log; do
    ln -s "$source/$name" "$root/$name"
done
for name in lcdm_g434_enclosing lcdm_photometric_l12_geometry lcdm_photometric_base_coherence lcdm_base_spectra_camb; do
    git -C "$repo" show "$revision:provenance/tools/$name.py" > "$root/$name.py"
done
geometry=provenance/results/lcdm_g434_multifluid_l12_1594575
noise=provenance/results/qumond_gr_transfer_sampling_1272228
git -C "$repo" show "$revision:$geometry/audit_trace_coverage.py" > "$root/audit_trace_coverage.py"
git -C "$repo" show "$revision:$noise/verify_parent_noise.py" > "$root/verify_parent_noise.py"
git -C "$repo" show "$revision:$noise/parent_noise_hashes.json" > "$root/parent_noise_hashes.json"
printf 'analysis_revision=%s\nsource_job=%s\nsource_path=%s\nfree_before_bytes=%s\nRAMSES_snapshots=0\nnew_IC_fields=0\n' \
    "$revision" "$source_job" "$source" "$free_bytes" > "$root/output_policy.txt"
find "$source/ics" -type f -print0 | sort -z | xargs -0 sha256sum > "$root/source_fields.sha256"
sha256sum "$source/music.log" "$source/g434/"{wnoise_0008.bin,input_powerspec.txt,music.conf_log.txt} >> "$root/source_fields.sha256"

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
srun --mpi=pmi2 env -u LD_LIBRARY_PATH "$python" "$root/lcdm_g434_enclosing.py" verify \
    "$root" "$root/parent_noise_hashes.json" "$archive" "$root/enclosing_audit.json"
srun --mpi=pmi2 env -u LD_LIBRARY_PATH "$python" "$root/lcdm_photometric_l12_geometry.py" \
    "$root" 434 2196 > "$root/geometry_audit.log"
srun --mpi=pmi2 env -u LD_LIBRARY_PATH "$python" "$root/lcdm_photometric_base_coherence.py" \
    "$root" "$parent" "$root/analysis" 434 > "$root/analysis.log"
srun --mpi=pmi2 env -u LD_LIBRARY_PATH "$python" "$root/lcdm_base_spectra_camb.py" \
    "$root/ics/level_008" "$root/200/transfer_z49.dat" "$root/g434/input_powerspec.txt" \
    "$root/g434/music.conf_log.txt" "$root/analysis/camb" > "$root/camb_spectra.log"
sha256sum -c "$root/source_fields.sha256" --status
(
    cd "$root"
    find . -type f ! -name artifacts.sha256 ! -name COMPLETE -print0 | sort -z | xargs -0 sha256sum > artifacts.sha256
    sha256sum -c artifacts.sha256 --status
)
printf 'read_only_IC_analysis=complete\nRAMSES_snapshots=0\n' > "$root/COMPLETE"
