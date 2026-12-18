#!/bin/bash
#SBATCH --job-name=rar-q8-l14
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=320G
#SBATCH --time=02:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_smooth_l14_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_smooth_l14_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_smooth_l14.sbatch")
root=$base/runs/peak_smooth_l14_$SLURM_JOB_ID
prior=$base/runs/peak_pilot_l14_1775743_q
build=$base/builds/peak_smooth_$2
cd "$root"
mkdir claimed
test "$rev" = "$(cat revision.txt)"
test "$SLURM_NTASKS" = 16
cp "$0" job.sbatch
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 8589934592
(cd "$prior";grep -Fxq "L14_FIRST_STEP_VERIFIED q" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build";grep -Fxq Q8_RELINK_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cmp "$build/reference" "$prior/ramses_final3d"
cmp effective.nml "$prior/effective.nml"
cmp effective.nml <(git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743_q/effective.nml")
cp "$build/ramses_final3d" .
cp "$prior"/{registration.json,qumond_g434_sources.py,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
for name in ic{8..14} ssp;do ln -s "$prior/$name" .;done
echo "L14 QUMOND first step at z=99, degree 8. $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No dumps or backups. Budget 8 GiB free=$free" > output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt registration.json ramses_final3d *.py ic*/ic_* ssp/* "$build/artifacts.sha256" "$prior/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
level=14
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
# Two finest cells in fractional box units for this no-birth startup test.
width=0.000244140625
if [[ $level == 14 ]];then width=0.0001220703125;fi
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=$width RAR_NATIVE_SINK_CLOUD_WIDTH=$width
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi; done
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#outputs[@]}" = 0 && test "${#backups[@]}" = 0
env -u LD_LIBRARY_PATH "$py" -B qumond_g434_sources.py audit rank_0.log --expected-steps 1 --timestep-cap 0.01 --adaptive --registration registration.json > summary.json
env -u LD_LIBRARY_PATH "$py" -B -c 'import json; p=json.load(open("summary.json")); assert abs(p["gas_mass"]-1.)<1e-5, p["gas_mass"]'
env -u LD_LIBRARY_PATH "$py" -IsB - "$prior" > comparison.json <<'PY'
import json,sys,numpy as np
from pathlib import Path
def read(folder):
    summary=json.loads((folder/"summary.json").read_text())
    elapsed=float((folder/"timing.txt").read_text().split("=")[1])
    timer,=[float(s.split()[2]) for s in (folder/"rank_0.log").read_text().splitlines() if s.split()[-1:]==["poisson"]]
    return summary,elapsed,timer
old,wall0,p0=read(Path(sys.argv[1]))
new,wall,p=read(Path("."))
for key in ("leaves","final_leaves","completed_steps","regrids","stars","sinks","timesteps"):
    assert old[key]==new[key],key
for key in ("gas_mass","final_scale_factor","final_gas_energy","rms_force"):
    np.testing.assert_allclose(new[key],old[key],rtol=5e-8,atol=0)
np.testing.assert_allclose(new["final_gas_momentum"],old["final_gas_momentum"],atol=1e-15,rtol=0)
print(json.dumps(dict(baseline_s=wall0,trial_s=wall,baseline_poisson_s=p0,trial_poisson_s=p,
                      baseline_iterations=old["iterations"],trial_iterations=new["iterations"],
                      relative_force_rms_change=(np.array(new["rms_force"])/old["rms_force"]-1).tolist()),
                 allow_nan=False,indent=2))
PY
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 8589934592
sha256sum job.sbatch revision.txt effective.nml output_policy.txt inputs.sha256 timing.txt rank_*.log summary.json comparison.json > artifacts.sha256
echo Q8_L14_FIRST_STEP_VERIFIED > COMPLETE
