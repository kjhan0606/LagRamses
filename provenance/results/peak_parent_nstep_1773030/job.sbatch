#!/bin/bash
#SBATCH --job-name=rar-q100-step
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_qstep_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_qstep_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_qstep.sbatch")
seed=$base/initial_conditions/peak_parent_music_1772889
prior=$base/runs/g434_qumond_parent_target_1766826
build=$base/builds/qumond_g434_fft_1764118
(cd "$seed"; grep -Fxq PAIRED_PARENT_FIELDS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$prior"; grep -Fxq G434_QUMOND_PARENT_GATE_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build"; grep -Fxq G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
budget=1073741824
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt "$budget"
model=${2:-Q}
case "$model" in
    Q) mond=.true.; tag=qstep ;;
    N) mond=.false.; tag=nstep ;;
    *) exit 2 ;;
esac
out=$base/runs/peak_parent_${tag}_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$prior/effective.nml" .
cp "$build/ramses_final3d" .
cp "$build/revisions.txt" executable_revisions.txt
printf '%s  %s\n' 08a9ba50d0e8ab1eb1ea58ec259db6682cd7d21acce4628161a49cdb10ef7655 effective.nml \
 e2aaca51c3b2d275f1e99617ce53e96099bf045060550e9f5946583a504b8286 ramses_final3d | sha256sum --strict --status -c -
ln -s "$prior/ssp" ssp
mkdir ic8
ln -s "$seed"/q/ics/level_008/ic_{deltab,velbx,velby,velbz} ic8/
git -C "$repo" show "$rev:provenance/tools/lcdm_g434_metal_layout.py" > lcdm_g434_metal_layout.py
/home/kjhan/miniconda3/bin/python3 -B - <<'PY'
from pathlib import Path
import struct
from lcdm_g434_metal_layout import uniform_files
folder = Path("ic8")
with (folder/"ic_deltab").open("rb") as f:
    header = struct.unpack("<i3i9fi",f.read(56))
if header[1:4]!=(256,)*3 or abs(header[4]*256*.6736-100)>1.e-4 or abs(header[8]-.01)>1.e-8:
    raise ValueError("Unexpected 100 Mpc/h input header")
# Use the current geometry for primordial fields. No refinement map enters the solver.
template = folder/"ic_refmap"
template.symlink_to("ic_deltab")
for check in (False,True):
    uniform_files(folder,{1:0.,2:.76,3:.24},check=check)
template.unlink()
PY
if [[ $model == N ]]; then
    ref=$base/runs/peak_parent_qstep_1772901
    (cd "$ref"; grep -Fxq Q100_TWO_STEPS_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cmp effective.nml "$ref/effective.nml"
    cmp ramses_final3d "$ref/ramses_final3d"
    for file in ic8/ic_*; do cmp "$file" "$ref/$file"; done
    sed -i 's/^ use_mond=.true.$/ use_mond=.false./' effective.nml
fi
steps=2
target=1.1
script=provenance/tools/g434_qumond_parent_target
for field in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.false. rt=.false. \
    "radiation_transport='none'" levelmin=8 levelmax=9 ngridtot=8000000 ngridmax_auto=.false. \
    'nsubcycle=2*1' 'm_refine=-1.' 'ic_refmap_fixed=.false.' "nstepmax=$steps" noutput=1 \
    "aout=$target" tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    "use_mond=$mond" use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    "riemann='hllc'" pressure_fix=.false. cooling=.true. metal=.true. sink_AGN=.false. agn=.false. smbh=.false. bondi=.false. \
    create_sinks=.false. dust_mass_enabled=.false.; do
    grep -Fxq "$field" <(sed 's/^[[:space:]]*//' effective.nml)
done
test "$(grep -c '^ initfile(' effective.nml)" = 1
echo "Two fixed L8 baryon-only steps with use_mond=$mond in 100 Mpc/h. Cooling and stellar channels active, no unresolved AGN, dust or RT. $out/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9 no snapshots or backups. Budget=$budget free=$free." | tee output_policy.txt
git -C "$repo" archive "$rev" provenance/tools/{g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
sha256sum job.sbatch revision.txt executable_revisions.txt ramses_final3d effective.nml output_policy.txt *.py provenance/tools/*.py tests/*.py ic8/ic_* ssp/* "$seed/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT=0.085 RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
test -z "$(find . -maxdepth 1 -type d -name 'output_*' -print -quit)"
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB "$script.py" gate rank_0.log > summary.json
if [[ $model == N ]]; then
    grep -Eq 'RAR_COMPOSITE_MODEL_V1[[:space:]]+F[[:space:]]+0' rank_0.log
    if grep -Eq 'RAR_COMPOSITE_MODEL_V1[[:space:]]+T' rank_0.log; then exit 1; fi
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB - "$ref/summary.json" <<'CHECK'
import json, sys
q, n = (json.load(open(f)) for f in (sys.argv[1],"summary.json"))
for key in ("steps","time_start","time_final","min_dt","aexp","leaves"):
    assert q[key] == n[key], key
assert 0 < n["final_rms_force"] != q["final_rms_force"]
CHECK
fi
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
sha256sum inputs.sha256 effective.nml executable_revisions.txt summary.json timing.txt rank_*.log > artifacts.sha256
echo "${model}100_TWO_STEPS_VERIFIED" > COMPLETE
