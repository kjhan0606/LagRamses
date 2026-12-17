#!/bin/bash
#SBATCH --job-name=rar-q-peak-l13-ic
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_peak_l13_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_peak_l13_ic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full analysis revision}
transfer_id=${2:?completed extended transfer}
origin_id=${3:?completed parent origin tracer}
later_id=${4:?completed later parent}
radius=${5:?selected parent-cell radius}
for id in "$transfer_id" "$origin_id" "$later_id"; do [[ $id =~ ^[0-9]+$ ]]; done
old=$base/initial_conditions/qumond_g434_zoom_ic_1762920
verified=$base/initial_conditions/qumond_g434_zoom_ic_1763070
lcdm=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
registration=$base/initial_conditions/qumond_peak_zoom_registration_1767536
transfer=$base/analysis/qumond_z99_l13_$transfer_id
origin=$base/runs/g434_parent_origin_tag_$origin_id
later=$base/runs/g434_qumond_parent_later_$later_id
peak=$repo/provenance/results/g434_parent_peak_registration_1766875/registration.json
runner=provenance/tools/qumond_peak_l13_ic.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
(cd "$verified"; grep -Fxq GROUP434_Z99_BARYON_DIAGNOSTIC_IC_VERIFIED COMPLETE; sha256sum -c --status generation.sha256)
(cd "$old"; grep -E '  (build/MUSIC|transfer_z99.dat|normalization.json)$' inputs.sha256 | sha256sum -c --status)
(cd "$lcdm"; grep '  g434/wnoise_0008.bin$' reference_noise.sha256 | sha256sum -c --status)
(cd "$registration"; grep -Fxq QUMOND_PEAK_ZOOM_REGISTRATION_MEASURED COMPLETE; sha256sum -c --status artifacts.sha256)
(cd "$transfer"; grep -Fxq QUMOND_Z99_L13_TRANSFER_MEASURED COMPLETE; grep -Fxq fine_tighter case.txt; sha256sum -c --status artifacts.sha256)
(cd "$origin"; grep -Fxq G434_PARENT_ORIGIN_TARGET_MEASURED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
(cd "$later"; grep -Fxq G434_PARENT_LATER_TARGET_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
# Include padded grids, five GRAFIC fields, double-precision noise and temporary products.
# A new record permits reassessment of larger measured footprints before execution.
budget=17179869184
test "$free" -gt "$((2*budget))"
root=$base/initial_conditions/qumond_peak_l13_ic_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
cp "$old/music_revision.txt" .
cp "$0" job.sbatch
for name in qumond_peak_zoom_registration qumond_g434_zoom_ic qumond_noise_replay lcdm_g434_music_replay qumond_parent_spectra; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
py=/home/kjhan/miniconda3/bin/python
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PATH=/opt/ohpc/pub/intel/oneapi-2025.03/mpi/2021.17/bin:/home/kjhan/miniconda3/bin:$PATH
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:/home/kjhan/miniconda3/lib:${LD_LIBRARY_PATH:-}
# The selected radius is recorded with the exact parent diagnostics used in its selection.
env -u LD_LIBRARY_PATH "$py" -B - "$radius" "$registration/registration.json" "$origin/origin_mask.json" "$origin/summary.json" "$later/summary.json" <<'PY'
import json,math,sys
from pathlib import Path
radius=float(sys.argv[1])
if not math.isfinite(radius) or radius<=0:
    raise ValueError('Invalid selected radius')
register,origin,tag,later=(json.loads(Path(path).read_text()) for path in sys.argv[2:])
if register['initial_peak_old_xyz']!=origin['initial_center_xyz']:
    raise ValueError('Origin tracer and registered peak refer to different initial regions')
# Use the measured L10 extent to estimate the padded L13 bounding box.
shape=register['levels']['10']['shape_xyz']
ratio=radius/register['radius_parent_cells']
outer=math.ceil(max(shape)*ratio*8)
# Five single-precision fields and a double-precision noise cube at every nested level.
bytes_estimate=28*(outer**3)*8/7 + 28*256**3
if bytes_estimate>17179869184:
    raise ValueError('Padded IC size estimate exceeds the reserved budget')
record=dict(radius_parent_cells=radius,registered_centre=register['shifted_peak_box'],
            initial_tag=origin,tag_diagnostics=tag,later_parent_diagnostics=later,
            estimated_padded_ic_bytes=math.ceil(bytes_estimate),
            estimated_spherical_l13_cells=math.ceil(4*math.pi/3*(radius*32)**3))
Path('target_selection.json').write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')
PY
printf '%s\n' 'Independent peak-centred L13 GRAFIC hierarchy at z99, baryon-only GR diagnostic transfer.' \
    'The exact L8 phase anchor is retained. The new level 13 white noise has a deterministic seed.' \
    "Selected radius=$radius parent cells is provisional; no complete late-time Lagrangian catchment is established." \
    "MUSIC uses one thread to avoid the shared transfer interpolation cache race. No lagRamses steps, snapshots or backups. Padded IC budget=$budget bytes; free=$free." > output_policy.txt
cat output_policy.txt
srun --ntasks=1 --cpus-per-task=1 env -u LD_LIBRARY_PATH "$py" -B qumond_peak_zoom_registration.py prepare "$root" "$old" "$lcdm" --peak "$peak" --levelmax 13 --radius "$radius" --transfer "$transfer/fine_tighter"
sha256sum revision.txt music_revision.txt job.sbatch *.py output_policy.txt registration_input.json target_selection.json phase_anchor.bin \
    normalization.json transfer_z99.dat zoom/g434/music.conf "$transfer/artifacts.sha256" "$origin/artifacts.sha256" \
    "$later/artifacts.sha256" "$registration/artifacts.sha256" "$old/build/MUSIC" > inputs.sha256
(cd zoom/g434; srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 "$old/build/MUSIC" music.conf > ../music.log 2>&1)
if grep -Eiq 'ERROR:|FATAL|invalid conversion|(^|[^[:alpha:]])nan([^[:alpha:]]|$)' zoom/music.log; then exit 1; fi
srun --ntasks=1 --cpus-per-task=1 env -u LD_LIBRARY_PATH "$py" -B qumond_peak_zoom_registration.py verify "$root" "$old" "$lcdm"
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 registration.json zoom/music.log zoom/g434/music.conf_log.txt zoom/g434/wnoise_*.bin zoom/ics/level_*/ic_* > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf '%s\n' QUMOND_PEAK_L13_IC_MEASURED > COMPLETE
