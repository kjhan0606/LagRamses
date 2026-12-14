#!/bin/bash
#SBATCH --job-name=rar-g434-z99-ic
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_z99_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_z99_ic_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
source=$base/initial_conditions/lcdm_g434_multifluid_l12_enclosing_1596136
audit=lcdm_g434_enclosing_audit_1596320
root=$base/initial_conditions/lcdm_g434_enclosing_z99_${SLURM_JOB_ID:?}
revision=${1:?Pass the full RAR source revision}
python=/home/kjhan/miniconda3/bin/python3
test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/lcdm_g434_enclosing_z99.sbatch")
test -f "$base/analysis/$audit/COMPLETE"
test "${SLURM_NTASKS:?}" -eq 1
test "${SLURM_CPUS_PER_TASK:?}" -eq 1
free_bytes=$(df -B1 "$base" | awk 'END {print $4}')
test "$free_bytes" -ge $((96*1024**3))
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
mkdir "$root/g434" "$root/200"
cd "$root"
cp "$0" job.sbatch
printf '%s\n' "$revision" > source_revision.txt
printf 'IC and work budget 64 GiB; minimum free 96 GiB; free before %s bytes\nRAMSES evolution and snapshots 0\n' "$free_bytes" > storage_policy.txt
git -C "$repo" show "$revision:provenance/results/$audit/source_fields.sha256" > reference_fields.sha256
(cd "$source" && sha256sum --status -c "$root/reference_fields.sha256")
for tool in lcdm_g205_z99_highk_camb lcdm_photometric_l12_geometry lcdm_g434_trace_density lcdm_g434_mode_pairs lcdm_g434_fine_modes; do
    git -C "$repo" show "$revision:provenance/tools/$tool.py" > "$tool.py"
done
(cd "$source" && sha256sum -c inputs.sha256 --status)
cp -p "$source/MUSIC" .
cp -p "$source/g434/points.txt" g434/
cp -p "$source/g434/music.conf" z49.conf
printf '%s  %s\n' 687220cdb68d6ee9fafd4da3a23b1ef751dcb10d3ce621a183ee1fd66f9fe415 MUSIC \
    d056eb0fa35ff54ca74a593a7dde156e9c6fe199f797b0dcd61361e378dc6eb5 z49.conf | sha256sum -c --status
sed -e 's/^zstart = 49$/zstart = 99/' -e 's@^transfer_file = ../200/transfer_z49.dat$@transfer_file = ../200/transfer_z99.dat@' \
    -e '/^\[random\]$/a restart = yes' z49.conf > g434/music.conf
grep -Fxq 'zstart = 99' g434/music.conf
grep -Fxq 'restart = yes' g434/music.conf
grep -Fxq 'transfer_file = ../200/transfer_z99.dat' g434/music.conf

# Private copies keep the previously verified realization intact on every level.
noise=(g434/wnoise_00{08,09,10,11,12}.bin)
(cd "$source" && sha256sum "${noise[@]}") > reference_noise.sha256
for file in "${noise[@]}"; do
    cp -p --reflink=auto "$source/$file" "$file"
    chmod a-w "$file"
done
sha256sum -c reference_noise.sha256 --status

export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_CAMB_OUTPUT="$root/200" RAR_CAMB_SAMPLING=200 RAR_CAMB_REDSHIFT=99 RAR_CAMB_KMAX_MPC=1024
env -u LD_LIBRARY_PATH "$python" lcdm_g205_z99_highk_camb.py > camb.log
env -u LD_LIBRARY_PATH "$python" - "$source/200/settings.json" <<'PY'
import json
import sys
from pathlib import Path
import numpy as np

old = json.loads(Path(sys.argv[1]).read_text())
new = json.loads(Path("200/settings.json").read_text())
for key in ("cosmology", "accuracy", "camb_version", "requested_kmax_Mpc_inv", "sampling_per_log"):
    if new[key] != old[key]:
        raise ValueError(f"CAMB settings differ for {key}")
table = np.loadtxt("200/transfer_z99.dat")
corner = np.sqrt(3) * np.pi * 4096 / 25
if (new["redshift"] != 99 or old["redshift"] != 49 or table.shape != (new["rows"], 13)
        or not np.isfinite(table).all() or not np.all(np.diff(table[:, 0]) > 0)
        or not 0 < table[0, 0] <= 2*np.pi/25 or table[-1, 0] < corner
        or abs(new["sigma8_z0"] - old["sigma8_z0"]) > 1e-4):
    raise ValueError("Invalid transfer table or inconsistent normalization")
PY
(cd g434 && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$root/MUSIC" music.conf > "$root/music.log" 2>&1)
if grep -Eiq 'ERROR:|FATAL|invalid conversion|(^|[^[:alpha:]])nan([^[:alpha:]]|$)' music.log; then
    echo "MUSIC reported an error" >&2
    false
fi
grep -q 'Density calculation took .* with 1 threads' music.log
# The matching IC pair must read each private cache on all four field passes.
if grep -Eq 'Storing white noise field|Generating random numbers' g434/music.conf_log.txt; then
    echo 'Unexpected white-noise generation during restart' >&2
    false
fi
for file in "${noise[@]}"; do
    marker="Loading white noise from file '${file##*/}'"
    before=$(grep -Fc "$marker" "$source/g434/music.conf_log.txt")
    after=$(grep -Fc "$marker" g434/music.conf_log.txt)
    printf '%s %s %s\n' "$file" "$before" "$after" >> cache_reads.txt
    test "$before" -eq 4
    test "$after" -eq "$before"
done
cmp <(grep -F 'Domain will be shifted by' "$source/music.log") <(grep -F 'Domain will be shifted by' music.log)
for level in 008 009 010 011 012; do
    mask=ics/level_$level/ic_refmap
    # The start scale factor is the only differing float, at file offsets 32..35.
    cmp -n 32 "$source/$mask" "$mask"
    cmp -i 36 "$source/$mask" "$mask"
done
for epoch in 49 99; do
    input=$source
    if [[ "$epoch" == 99 ]]; then input=$root; fi
    env -u LD_LIBRARY_PATH "$python" lcdm_photometric_l12_geometry.py "$input" 434 2196 \
        --redshift "$epoch" --output "$root/geometry_z$epoch.json" > "geometry_z$epoch.log"
done
sha256sum -c --status reference_noise.sha256
env -u LD_LIBRARY_PATH "$python" lcdm_g434_trace_density.py "$source" "$root"
env -u LD_LIBRARY_PATH "$python" lcdm_g434_mode_pairs.py "$source" "$root"
env -u LD_LIBRARY_PATH "$python" lcdm_g434_fine_modes.py "$source" "$root"
size=$(du -sb "$root" | cut -f1)
test "$size" -le $((64*1024**3))
printf 'measured IC and work size %s bytes before final manifest\n' "$size" >> storage_policy.txt
{ sha256sum MUSIC *.py *.json *.log *.conf *.txt *.sbatch reference_*.sha256 g434/music.conf g434/music.conf_log.txt g434/input_powerspec.txt g434/points.txt 200/*
  find ics -type f -print0 | sort -z | xargs -0 sha256sum
} > artifacts.sha256
printf '%s\n' 'Z99_GROUP434_IC_AND_RAW_FIELD_COMPARISON_COMPLETE' > COMPLETE
