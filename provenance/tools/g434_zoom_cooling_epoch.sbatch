#!/bin/bash
#SBATCH --job-name=rar-g434-heat-restart
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=01:30:00
#SBATCH --array=0-3%2
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_zoom_heat_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_zoom_heat_%A_%a.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
tool=provenance/tools/g434_zoom_cooling_epoch.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$tool")
prior=$base/runs/qumond_g434_sources_1764616
config=$base/runs/qumond_g434_sources_1765622
build=$base/builds/g434_midpoint_1765995
placement=\${2:-default}
binding=()
executable=$build/ramses_final3d
case "$placement" in
    default)
        case "$SLURM_ARRAY_TASK_ID" in
            0) mode=endpoint; timestep=.170; steps=1 ;;
            1) mode=endpoint; timestep=.085; steps=2 ;;
            2) mode=both; timestep=.170; steps=1 ;;
            3) mode=both; timestep=.085; steps=2 ;;
            *) exit 2 ;;
        esac
        name=g434_zoom_heat_$SLURM_JOB_ID
        ;;
    packed|split)
        mode=endpoint; timestep=.085; steps=1
        executable=$config/ramses_final3d
        name=g434_socket_pair_$SLURM_JOB_ID/$placement
        if [[ "$placement" == packed ]]; then distribution=block:block; else distribution=block:cyclic; fi
        binding=(--distribution="$distribution")
        export I_MPI_PIN=0
        ;;
    *) exit 2 ;;
esac
(cd "$prior"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256 checkpoint.sha256)
(cd "$config"; sha256sum --strict --status -c inputs.sha256 parents.sha256
 cmp "output_00003/data_00003.h5" "$prior/output_00003/data_00003.h5")
(cd "$build"; grep -Fxq G434_MIDPOINT_COOLING_RELINK_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256
 cmp reference-final3d "$config/ramses_final3d")
free=$(df -B1 --output=avail "$base/analysis" | tail -1)
budget=1073741824
test "$free" -gt "$budget"
out=$base/analysis/$name
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
cp "$executable" ramses_final3d
for path in "$config"/ic{8,9,10,11,12} "$config/ssp"; do ln -s "$path" .; done
mkdir output_00003
for name in COMPLETE data_00003.h5; do ln -s "$prior/output_00003/$name" "output_00003/$name"; done
git -C "$repo" archive "$rev" provenance/tools tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py | tar -xf -
py=/home/kjhan/miniconda3/bin/python
start=$("$py" -sB -c 'import json,sys; print(json.load(open(sys.argv[1]))["final_coarse_step"])' "$prior/summary.json")
test "$start" -eq 24
max_step=$((start+steps))
sed -e "s/^ nstepmax=72$/ nstepmax=$max_step/" -e 's/^ foutput=72$/ foutput=1000000000/' \
    "$config/effective.nml" > effective.nml
for setting in "nstepmax=$max_step" nrestart=3 noutput=1 aout=1.1 tout=1.0d100 \
    foutput=1000000000 fbackup=1000000000 cosmo=.true. hydro=.true. pic=.true. poisson=.true. \
    use_mond=.true. use_fftw=.true. rt=.false. sink=.true. sink_AGN=.true. cooling=.true. \
    "cooling_method='original'" metal=.true. jeans_ncells=0. T2_star=0. isothermal=.false. \
    dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true.; do
    grep -Fxq "$setting" <(sed -E 's/^[[:blank:]]*//;s/[[:blank:]]*$//' effective.nml)
done
printf '%s\n' "Effective namelist: $out/effective.nml" "Executable: $executable, method: $mode, step: $timestep, intervals: $steps, placement: $placement" \
    "Checkpoint: $prior/output_00003 (read-only input links)." \
    "noutput=1 aout=1.1 tout=1e100 foutput=1e9 fbackup=1e9." \
    "No new snapshots or backups. Diagnostics budget $budget bytes. Available bytes $free." | tee output_policy.txt
sha256sum revision.txt job.sbatch effective.nml ramses_final3d output_policy.txt \
    "$prior/checkpoint.sha256" "$config/inputs.sha256" "$build/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT="$timestep" RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.000244140625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.000244140625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
if [[ "$mode" == both ]]; then export RAR_COOLING_EPOCH="$mode"; fi
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --nodes=1 --ntasks=16 --cpu-bind=cores "\${binding[@]}" \
    --output='rank_%t.log' --error='rank_%t.log' \
    bash -c 'cpu=$(sed -n "s/^Cpus_allowed_list:[[:blank:]]*//p" /proc/self/status)
             [[ "$cpu" =~ ^[0-9]+$ ]] || exit 33
             socket=$(cat "/sys/devices/system/cpu/cpu$cpu/topology/physical_package_id")
             printf "RAR_CPU_PLACEMENT %s %s %s\\n" "$SLURM_PROCID" "$cpu" "$socket"
             exec ./ramses_final3d effective.nml' > launcher.log 2>&1; } 2> timing.txt
grep -Fq 'Run completed' rank_0.log
if grep -Eqi 'FATAL:|failed to converge|ERROR:|NaN/Inf detected|Native composite .*failed' rank_*.log; then exit 1; fi
markers=$(grep -c RAR_COOLING_MIDPOINT_V1 rank_0.log || true)
if [[ "$mode" == both ]]; then test "$markers" -eq "$steps"; else test "$markers" -eq 0; fi
test "$(find . -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -printf '%f\n')" = output_00003
test -L output_00003/data_00003.h5
test "$(du -sb "$out" | cut -f1)" -lt "$budget"
export PYTHONPATH="$out/provenance/tools:$out/tests"
"$py" -sB provenance/tools/qumond_g434_sources.py audit rank_0.log --adaptive \
    --resume-from "$prior/summary.json" --expected-steps "$steps" --timestep "$timestep" > summary.json
"$py" -sB - <<'PY' > thermal.json
from pathlib import Path
import json
from g434_uniform_heat import zoom
print(json.dumps(zoom(Path("rank_0.log")), indent=2, allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 rank_*.log launcher.log timing.txt summary.json thermal.json > artifacts.sha256
printf 'G434_ZOOM_COOLING_EPOCH_VERIFIED\n' > COMPLETE
