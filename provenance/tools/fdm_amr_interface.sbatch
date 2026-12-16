#!/bin/bash
#SBATCH --job-name=rar-fdm-amr-interface
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_interface_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_interface_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the analysis revision}
gate_job=${2:?Pass the completed clock gate job}
profile=${3:-synchronous}
[[ "$profile" == synchronous || "$profile" == subcycle ]]
[[ "$gate_job" =~ ^[1-9][0-9]*$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_interface.sbatch")
gate=$base/runs/fdm_amr_clock_$gate_job
reference=$base/runs/fdm_spatial_convergence_1765652
synchronous=$base/runs/fdm_amr_interface_1765791
(cd "$gate" && grep -Fxq FDM_AMR_CLOCK_REPRODUCTION_MEASURED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 executable.sha256)
(cd "$reference" && grep -Fxq FDM_NONLINEAR_FORCE_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256)
binary=$(sed -n 's/^binary=//p' "$gate/binary_origin.txt")
[[ "$binary" =~ ^/gpfs/kjhan/RAR_QUMOND/builds/bimond_rational_[1-9][0-9]*/ramses_final3d$ ]]
test -x "$binary"
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 4294967296
root=$base/runs/fdm_amr_interface_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
cp -pR "$gate"/{ic,ic_fine} .
cases=(all_wave hjm_wave uniform)
analysis_args=()
if [[ "$profile" == subcycle ]]; then
    (cd "$synchronous" && grep -Fxq FDM_AMR_INTERFACE_MEASURED COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    ln -s "$synchronous/all_wave" "$synchronous/uniform" .
    cases=(hjm_wave hjm_subcycle)
    analysis_args=(--subcycle --spectral-bands)
fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 RAR_FDM_CLOCK=1 PYTHONPATH=$root/tests
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)
"${py[@]}" - "$gate/clock.json" "$profile" <<'PY'
import json
from pathlib import Path
import sys

report = json.loads(Path(sys.argv[1]).read_text())
for name in (("hjm_wave",) if sys.argv[2] == "subcycle" else ("all_wave", "hjm_wave")):
    record = report[name]
    if not (record["matched"] and record["committed_intervals_verified"]):
        raise SystemExit(f"Unverified shared AMR clock: {name}")
    if record["refined_oct_counts"] != [4096]:
        raise SystemExit(f"Refinement patch changed: {name}")
PY
aout=0.009899999778717757,0.0101
printf '%s\n' "Fixed two-level interface and uniform 128-cubed reference. Profile $profile." \
  "Initial and final dump in each arm. noutput=2, aout=$aout, tout=1e100,1e100." \
  'Synchronous profile writes six dumps (about 1.25 GB). Subcycle profile writes four AMR dumps (about 0.32 GB) and uses existing controls.' \
  'Limits are 160 MiB per AMR dump and 672 MiB per uniform dump.' \
  'Periodic and backup counters equal 1e9. No backups. Effective inputs listed below.' \
  "Free bytes before launch: $free." > output_policy.txt
for case in "${cases[@]}"; do
    mkdir "$case"
    if [[ "$case" == uniform ]]; then
        source=$reference/positive_128/effective.nml
        input=../ic_fine
    else
        source=$gate/$case/effective.nml
        if [[ "$case" == hjm_subcycle ]]; then source=$gate/hjm_wave/effective.nml; fi
        input=../ic
    fi
    sed -e "s|^ initfile(1)=.*$| initfile(1)='$input'|" \
        -e 's/^ nstepmax=.*$/ nstepmax=32/' -e 's/^ noutput=.*$/ noutput=2/' \
        -e "s/^ aout=.*$/ aout=$aout/" -e 's/^ tout=.*$/ tout=1.0d100,1.0d100/' \
        "$source" > "$case/effective.nml"
    if [[ "$profile" == subcycle && "$case" == hjm_wave ]]; then
        sed -i 's/^ nsubcycle=2,1$/ nsubcycle=1,1/' "$case/effective.nml"
        grep -Fxq ' nsubcycle=1,1' "$case/effective.nml"
    fi
    if [[ "$case" == hjm_subcycle ]]; then grep -Fxq ' nsubcycle=2,1' "$case/effective.nml"; fi
    for value in 'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'poisson=.true.' 'sink=.false.' \
        'rt=.false.' 'metal=.false.' 'cooling=.false.' 'dust_mass_enabled=.false.' 'use_fftw=.true.' \
        'use_fdm=.true.' 'levelmax=7' 'match_aout=.true.' 'nstepmax=32' 'noutput=2' "aout=$aout" \
        'tout=1.0d100,1.0d100' 'foutput=1000000000' 'fbackup=1000000000'; do
        grep -Fxq " $value" "$case/effective.nml"
    done
    printf '%s\n' "effective=$root/$case/effective.nml" >> output_policy.txt
done
sha256sum "$binary" "$gate/artifacts.sha256" "$reference/inputs.sha256" \
    revision.txt job.sbatch output_policy.txt ic/ic_* ic_fine/ic_* tests/*.py provenance/tools/*.py \
    {all_wave,hjm_wave,uniform}/effective.nml > inputs.sha256
if [[ "$profile" == subcycle ]]; then sha256sum "$synchronous/artifacts.sha256" hjm_subcycle/effective.nml >> inputs.sha256; fi
cat output_policy.txt
for case in "${cases[@]}"; do
    (
        cd "$case"
        if [[ "$case" == hjm_subcycle ]]; then export RAR_FDM_HJM_SUBCYCLE=1; fi
        srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores "$binary" effective.nml > run.log 2>&1
        grep -Fq 'Run completed' run.log
        grep -Fq 'FFT direct solve DONE' run.log
        if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
        shopt -s nullglob
        snapshots=(output_[0-9]*)
        backups=(backup_[0-9]*)
        test "${#snapshots[@]}" -eq 2
        test "${#backups[@]}" -eq 0
        cap=$((160*1024*1024))
        if [[ "$case" == uniform ]]; then cap=$((672*1024*1024)); fi
        for id in 00001 00002; do
            test -f "output_$id/COMPLETE"
            test "$(stat -c %s "output_$id/data_$id.h5")" -le "$cap"
        done
    )
done
"${py[@]}" provenance/tools/fdm_amr_interface.py "$root" 0.0101 "${analysis_args[@]}" > interface.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 interface.json {all_wave,hjm_wave,uniform}/{run.log,output_*/data_*.h5,output_*/dm_run_provenance_*.txt} > artifacts.sha256
if [[ "$profile" == subcycle ]]; then
    sha256sum hjm_subcycle/{run.log,output_*/data_*.h5,output_*/dm_run_provenance_*.txt} >> artifacts.sha256
fi
echo FDM_AMR_INTERFACE_MEASURED > COMPLETE
