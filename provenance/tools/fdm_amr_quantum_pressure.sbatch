#!/bin/bash
#SBATCH --job-name=rar-fdm-hjm-qp
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_qp_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_qp_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the analysis revision}
reference=$base/runs/fdm_amr_wave_1766056
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_quantum_pressure.sbatch")
(cd "$reference" && grep -Fxq FDM_AMR_WAVE_CONTROLS_MEASURED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
spatial=$base/runs/fdm_amr_spatial_1766018
temporal=$base/runs/fdm_amr_temporal_1765993
initial=$base/runs/fdm_amr_interface_1765919
for run in "$spatial" "$temporal" "$initial"; do
    (cd "$run" && sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
binary=$(awk '$2 ~ /\/ramses_final3d$/ {print $2}' "$reference/inputs.sha256")
[[ "$binary" == "$base/builds/bimond_rational_1765870/ramses_final3d" && -x "$binary" ]]
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 536870912
root=$base/runs/fdm_amr_qp_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
ln -s "$reference"/{wave64,wave128,hjm_sync64,hjm_sub64,hjm_sub128,hjm_initial64} .
mkdir hjm_qp64
ln -s "$reference/hjm_sync64"/{ic,ic_fine} hjm_qp64/
sed 's/^ fdm_hjm_qp=.false.$/ fdm_hjm_qp=.true./' hjm_sync64/effective.nml > hjm_qp64/effective.nml
test "$(diff --changed-group-format='%<' --unchanged-group-format='' hjm_sync64/effective.nml hjm_qp64/effective.nml)" = ' fdm_hjm_qp=.false.'
test "$(diff --changed-group-format='%>' --unchanged-group-format='' hjm_sync64/effective.nml hjm_qp64/effective.nml)" = ' fdm_hjm_qp=.true.'
for key in 'fdm_use_hjm=.true.' 'fdm_hjm_qp=.true.' 'levelmin=6' 'levelmax=7' \
    'nsubcycle=1,1' 'fdm_cn_tol=1.0d-13' 'noutput=2' 'aout=0.009899999778717757,0.0101' \
    'tout=1.0d100,1.0d100' 'foutput=1000000000' 'fbackup=1000000000' \
    'hydro=.true.' 'poisson=.true.' 'pic=.false.' 'sink=.false.' 'rt=.false.' \
    'cooling=.false.' 'metal=.false.' 't_star=0.0' 'eps_star=0.0' 'abort_on_mg_nonconvergence=.true.'; do
    grep -Fxq " $key" hjm_qp64/effective.nml
done
printf '%s\n' 'Synchronous HJM base 64. The only namelist change is fdm_hjm_qp=.true.' \
    'noutput=2, aout=0.009899999778717757,0.0101. The first threshold writes the initial state at a~0.01.' \
    'Expect two 67571168 byte HDF5 files, capped at 160 MiB each. No periodic snapshots or backups.' \
    "Free bytes before launch: $free." "effective=$root/hjm_qp64/effective.nml" > output_policy.txt
cat output_policy.txt

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 RAR_FDM_CLOCK=1 PYTHONPATH=$root/tests
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)

sha256sum "$binary" "$reference"/{artifacts.sha256,inputs.sha256,controls.json} \
    "$spatial/artifacts.sha256" "$temporal/artifacts.sha256" "$initial/artifacts.sha256" \
    job.sbatch revision.txt output_policy.txt hjm_qp64/effective.nml tests/*.py provenance/tools/*.py > inputs.sha256
(
    cd hjm_qp64
    test -s ic/ic_deltab
    test -s ic_fine/ic_deltab
    srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores "$binary" effective.nml > run.log 2>&1
    grep -Fq 'Run completed' run.log
    grep -Fq 'FFT direct solve DONE' run.log
    grep -Eq 'qp on fluid=[[:space:]]*T' run.log
    if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
    shopt -s nullglob
    snapshots=(output_[0-9]*)
    backups=(backup_[0-9]*)
    test "${#snapshots[@]}" -eq 2
    test "${#backups[@]}" -eq 0
    for id in 00001 00002; do
        test -f "output_$id/COMPLETE"
        test "$(stat -c %s "output_$id/data_$id.h5")" -le "$((160*1024*1024))"
    done
)
"${py[@]}" provenance/tools/fdm_amr_interface.py "$root" 0.0101 --wave-controls --quantum-pressure > controls.json
"${py[@]}" - "$reference/controls.json" <<'PY'
import json
from pathlib import Path
import sys
archived = json.loads(Path(sys.argv[1]).read_text())
reproduced = json.loads(Path("controls.json").read_text())
del reproduced["histories"]["hjm_qp64"]
for band in reproduced["comparisons"].values():
    del band["quantum_pressure_only64"]
    del band["quantum_pressure_vs_wave64"]
if archived != reproduced:
    raise ValueError("Existing wave control comparisons did not reproduce")
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 controls.json hjm_qp64/{run.log,output_*/data_*.h5,output_*/dm_run_provenance_*.txt} > artifacts.sha256
echo FDM_AMR_QUANTUM_PRESSURE_MEASURED > COMPLETE
