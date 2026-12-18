#!/bin/bash
#SBATCH --job-name=rar-q-peak-l13-mass
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=320G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_peak_l13_gate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_peak_l13_gate_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?full source revision}
ic_job=${2:?completed independent L13 IC}
ngrid=${3:?grid capacity selected from registered IC and allocated memory}
build_id=${4:?verified inventory relink job}
[[ $ic_job =~ ^[0-9]+$ && $ngrid =~ ^[0-9]+$ && $build_id =~ ^[0-9]+$ ]]
seed=$base/initial_conditions/qumond_peak_l13_ic_$ic_job
donor=$base/runs/qumond_g434_sources_1765622
fft=$base/builds/qumond_peak_l13_inventory_$build_id
runner=provenance/tools/qumond_peak_l13_inventory_gate.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
(cd "$seed"; grep -Fxq QUMOND_PEAK_L13_IC_MEASURED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$donor"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$fft"; grep -Fxq QUMOND_L13_INVENTORY_RELINK_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
mode=${5:-zoom}
threshold=262144.,32768.,4096.,512.,64.
policy='eight-mean-density zoom background'
case "$mode" in
    zoom) grep -Fxq "$rev" "$fft/revision.txt" ;;
    replay)
        failed=$base/runs/qumond_peak_l13_gate_1768859
        grep -Fxq 499d007ac803395aae456fb8a1005b33d9394854 "$fft/revision.txt"
        git -C "$repo" diff --exit-code "$(cat "$fft/revision.txt")" "$rev" -- patch/lagRamses/qumond_composite_runtime.f90
        (cd "$failed"; test -f FAILED; sha256sum --strict --status -c inputs.sha256)
        threshold=32768.,4096.,512.,64.,8.
        policy='original one-mean-density regression only'
        ;;
    *) exit 2 ;;
esac
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 17179869184
root=$base/runs/qumond_peak_l13_gate_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$seed" > seed_path.txt
cp "$seed/registration.json" registration.json
cp "$fft/ramses_final3d" .
ln -s "$donor/ssp" ssp
for name in qumond_g434_sources lcdm_g434_metal_layout qumond_zoom_tracer; do git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"; done
for name in check_qumond_cosmo_step check_grafic_zoom_reader; do git -C "$repo" show "$rev:tests/$name.py" > "$name.py"; done
for level in 8 9 10 11 12 13; do
    mkdir "ic$level"
    printf -v location 'level_%03d' "$level"
    for name in ic_deltab ic_velbx ic_velby ic_velbz ic_refmap; do ln -s "$seed/zoom/ics/$location/$name" "ic$level/$name"; done
done
py=/home/kjhan/miniconda3/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B - "$ngrid" "$SLURM_NTASKS" <<'PY'
import json,sys
from pathlib import Path
from lcdm_g434_metal_layout import uniform_files

reg=json.loads(Path('registration.json').read_text())
levels=reg['levels']
planned=256**3+7*sum(levels[str(level)]['marked_cells'] for level in range(8,13))
# This estimate excludes buffer octs; the allocation must exceed the total
# physical oct count, and the real startup verifies the native mesh.
physical_oct_estimate=(planned-1)//7
capacity=int(sys.argv[1]); ranks=int(sys.argv[2])
if capacity<=physical_oct_estimate:
    raise ValueError('Requested grid capacity smaller than the physical oct estimate')
for level in range(8,14):
    folder=Path(f'ic{level}')
    fractions={1:0.,2:.76,3:.24,13:level/128.}
    uniform_files(folder,fractions)
    uniform_files(folder,fractions,check=True)
report=dict(estimated_leaves=planned,estimated_physical_octs=physical_oct_estimate,
            requested_total_grid_capacity=capacity,ranks=ranks,finest_marked_cells=levels['13']['marked_cells'],
            initial_chemistry={'Z':0.,'H':.76,'He':.24},refinement_tag='initial level / 128')
Path('stage.json').write_text(json.dumps(report,indent=2)+'\n')
PY
sed -e "s/^ m_refine=.*/ m_refine=$threshold/" -e 's/^ nrestart=3$/ nrestart=0/' -e 's/^ nstepmax=72$/ nstepmax=1/' -e 's/^ foutput=72$/ foutput=1000000000/' \
    -e "s/^ ngridtot=40000000$/ ngridtot=$ngrid/" -e '/^ initfile(5)=/a\ initfile(6)="ic13"' \
    -e '/^ informat=/d' "$donor/effective.nml" > effective.nml
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.true.' 'sink=.true.' 'poisson=.true.' 'use_mond=.true.' 'use_fftw=.true.' 'nrestart=0' 'nstepmax=1' 'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' 'levelmin=8' 'levelmax=13' "ngridtot=$ngrid" 'nsubcycle=6*1' 'ic_refmap_fixed=.false.' "m_refine=$threshold" 'abort_on_mg_nonconvergence=.true.' 'sink_AGN=.true.' 'agn=.true.' 'cooling=.true.' 'metal=.true.' 'rt=.false.' 'dust_mass_enabled=.false.'; do grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml); done
if [[ $mode == replay ]]; then
    cmp effective.nml "$failed/effective.nml"
    cmp registration.json "$failed/registration.json"
    grep '  ic[0-9]*/ic_' "$failed/inputs.sha256" | sha256sum --strict --status -c -
fi
printf '%s\n' "Independent L13 QUMOND first interval with corrected remap inventory, $policy." \
    'Primordial chemical fractions, high-resolution tracer, cooling, stellar and sink/AGN controls from verified Group 434 production deck.' \
    "Effective namelist=$root/effective.nml. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9 nstepmax=1. No simulation snapshots or backups. Available bytes=$free." > output_policy.txt
cat output_policy.txt
cat stage.json
sha256sum job.sbatch revision.txt seed_path.txt registration.json effective.nml stage.json output_policy.txt ramses_final3d *.py ic*/ic_* "$seed/artifacts.sha256" "$fft/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_DYNAMIC=FALSE
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
# Keep the same physical stellar and sink cloud width as the verified parent zoom.
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.000244140625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.000244140625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi; done
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#outputs[@]}" = 0 && test "${#backups[@]}" = 0
env -u LD_LIBRARY_PATH "$py" -B qumond_g434_sources.py audit rank_0.log --expected-steps 1 --timestep-cap 0.01 --adaptive --registration registration.json > summary.json
env -u LD_LIBRARY_PATH "$py" -B -c 'import json; p=json.load(open("summary.json")); assert abs(p["gas_mass"]-1.)<1e-5, p["gas_mass"]'
receipt=QUMOND_PEAK_L13_NATIVE_READER_VERIFIED
extra=()
if [[ $mode == replay ]]; then
    env -u LD_LIBRARY_PATH "$py" -B - > remap.json <<'PY'
import json
from pathlib import Path
import numpy as np
from check_qumond_cosmo_step import records
events = np.asarray(json.loads(Path("summary.json").read_text())["regrids"])
inventory = records(Path("rank_0.log").read_text(), "RAR_QUMOND_REGRID_INVENTORY_V1", 20)
if events.shape != (1,4) or inventory.shape != (1,20) or not np.isfinite(inventory).all():
    raise ValueError("Expected one complete remap with 18 gas components")
np.testing.assert_array_equal(events[0,2:], [47600715,111414780])
np.testing.assert_array_equal(inventory[:,:2], events[:,:2])
errors = abs(inventory[0,2:])
if errors[0] > 1e-12 or errors.max() > 1e-11:
    raise ValueError("Nonconservative remap")
print(json.dumps(dict(event=events[0].tolist(), absolute_scaled_errors=errors.tolist()), indent=2))
PY
    extra=(remap.json)
    receipt=QUMOND_PEAK_L13_ORIGINAL_REMAP_VERIFIED
fi
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 summary.json timing.txt rank_*.log "${extra[@]}" > artifacts.sha256
echo "$receipt" > COMPLETE
