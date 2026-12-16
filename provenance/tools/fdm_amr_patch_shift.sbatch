#!/bin/bash
#SBATCH --job-name=rar-fdm-patch-shift
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_shift_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_shift_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the analysis revision}
reference=$base/runs/fdm_amr_wave_1766056
ic_root=$base/runs/fdm_amr_temporal_1765993
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_patch_shift.sbatch")
(cd "$reference" && grep -Fxq FDM_AMR_WAVE_CONTROLS_MEASURED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$ic_root" && sha256sum --strict --status -c inputs.sha256)
binary=$(awk '$2 ~ /\/ramses_final3d$/ {print $2}' "$reference/inputs.sha256")
[[ "$binary" == "$base/builds/bimond_rational_1765870/ramses_final3d" && -x "$binary" ]]
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 1073741824
root=$base/runs/fdm_amr_shift_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_patch_shift,fdm_amr_boundary_sources,fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -

mkdir ic
for file in "$ic_root"/ic/ic_*; do
    if [[ "${file##*/}" != ic_refmap ]]; then ln -s "$file" ic/; fi
done
ln -s "$ic_root/ic_fine" .
export OPENBLAS_NUM_THREADS=1
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)
"${py[@]}" - "$ic_root/ic/ic_refmap" <<'PY'
from pathlib import Path
import sys

import numpy as np
from scipy.io import FortranFile

with FortranFile(sys.argv[1], 'r') as source:
    header = source.read_record(np.uint8)
    mask = np.stack([source.read_reals('<f4').reshape(64, 64) for _ in range(64)])
expected = np.zeros((64, 64, 64), dtype='<f4')
expected[24:40, 20:36, 24:40] = 1
np.testing.assert_array_equal(mask, expected)
with FortranFile(Path('ic/ic_refmap'), 'w') as target:
    target.write_record(header)
    for slab in np.roll(mask, 20, axis=2):
        target.write_record(slab)
PY

printf '%s\n' 'Base 64 synchronous HJM–wave and all-wave. Translate the fixed patch by 20 base cells in x.' \
    'Density and velocity IC files are reused by symlink. Only the base refinement mask is regenerated.' \
    'Each branch writes two snapshots with noutput=2 and aout=0.009899999778717757,0.0101.' \
    'The first threshold writes the initial state at a~0.01. Periodic output and backup counters are 1e9.' \
    'Expected HDF5 payload is 270284672 bytes across four dumps, capped at 160 MiB each. No backups.' \
    "Free bytes before launch: $free." > output_policy.txt
for name in wave_shift64 hjm_shift64; do
    mkdir "$name"
    source=$reference/wave64/effective.nml
    hjm=.false.
    if [[ "$name" == hjm_shift64 ]]; then
        source=$reference/hjm_sync64/effective.nml
        hjm=.true.
    fi
    ln -s ../ic ../ic_fine "$name/"
    sed 's/^ x_refine=2\*0.5$/ x_refine=2*0.8125/' "$source" > "$name/effective.nml"
    test "$(diff --changed-group-format='%<' --unchanged-group-format='' "$source" "$name/effective.nml")" = ' x_refine=2*0.5'
    test "$(diff --changed-group-format='%>' --unchanged-group-format='' "$source" "$name/effective.nml")" = ' x_refine=2*0.8125'
    for setting in "fdm_use_hjm=$hjm" 'fdm_hjm_qp=.false.' 'levelmin=6' 'levelmax=7' \
        'nsubcycle=1,1' 'aexp_step_limit=0.00078125' 'ic_refmap_fixed=.true.' \
        'noutput=2' 'aout=0.009899999778717757,0.0101' 'tout=1.0d100,1.0d100' \
        'foutput=1000000000' 'fbackup=1000000000' 'abort_on_mg_nonconvergence=.true.'; do
        grep -Fxq " $setting" "$name/effective.nml"
    done
    printf 'effective=%s/%s/effective.nml\n' "$root" "$name" >> output_policy.txt
done
cat output_policy.txt

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE RAR_FDM_CLOCK=1 PYTHONPATH=$root/tests

sha256sum "$binary" "$reference"/{artifacts.sha256,controls.json} "$ic_root/inputs.sha256" \
    job.sbatch revision.txt output_policy.txt ic/ic_* ic_fine/ic_* \
    {wave_shift64,hjm_shift64}/effective.nml tests/*.py provenance/tools/*.py > inputs.sha256
for name in wave_shift64 hjm_shift64; do
    (
        cd "$name"
        test -s ic/ic_deltab
        test -s ic_fine/ic_deltab
        srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores "$binary" effective.nml > run.log 2>&1
        grep -Fq 'Run completed' run.log
        grep -Fq 'FFT direct solve DONE' run.log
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
done
"${py[@]}" provenance/tools/fdm_amr_patch_shift.py "$reference" "$root" 0.0101 40 > shift.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 shift.json {wave_shift64,hjm_shift64}/{run.log,output_*/data_*.h5,output_*/dm_run_provenance_*.txt} > artifacts.sha256
echo FDM_AMR_PATCH_SHIFT_MEASURED > COMPLETE
