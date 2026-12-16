#!/bin/bash
#SBATCH --job-name=rar-wave-cooling
#SBATCH --array=0-3%4
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_wave_cooling_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_wave_cooling_%A_%a.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_wave_cooling.sbatch")
parent=$base/runs/paired_stream_pair_1760792_7c7c4124
built=$base/builds/paired_fft_1760792
fixture=$base/runs/paired_dense_1760211
mode=${2:-reference}
case "$mode:$SLURM_ARRAY_TASK_ID" in
  reference:0) gas=newtonian; dt=0.02; gate_steps=2; full_steps=68;;
  reference:1) gas=qumond; dt=0.02; gate_steps=2; full_steps=68;;
  reference:2) gas=newtonian; dt=0.01; gate_steps=4; full_steps=136;;
  reference:3) gas=qumond; dt=0.01; gate_steps=4; full_steps=136;;
  step_scan:0) gas=newtonian; dt=0.17; gate_steps=2; full_steps=8;;
  step_scan:1) gas=qumond; dt=0.17; gate_steps=2; full_steps=8;;
  step_scan:2) gas=newtonian; dt=0.085; gate_steps=2; full_steps=16;;
  step_scan:3) gas=qumond; dt=0.085; gate_steps=2; full_steps=16;;
  *) exit 3;;
esac
(cd "$parent"
 echo 'e5d26131bd9990b0f199c6a50b001362e514b299934f82a891337c0376e08bdc  stage.sha256'|sha256sum --status -c
 sha256sum --status -c stage.sha256 parents.sha256
 for n in 2 68;do
     d=mc/$gas/n$n
     grep -Fxq STREAM_PAIR_VERIFIED "$d/COMPLETE"
     sha256sum --status -c "$d"/{artifacts,inputs,raw}.sha256
 done)
(cd "$built"
 echo 'b61d08e9f1108550671758dd36f12c2314b23e420fd2e9c8769d1dc0223f4cb3  inputs.sha256'|sha256sum --status -c
 sha256sum --status -c inputs.sha256
 grep -Fxq FFT_BUILD_VERIFIED COMPLETE)
(cd "$fixture"; sha256sum --status -c fields.sha256 stage.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
root=$base/runs/paired_wave_cooling_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$gas $dt" > case.txt
git -C "$repo" archive "$rev" -- provenance/tools/{paired_wave_cooling,lcdm_g434_density_floor_summary,paired_dual_audit,paired_entropy,paired_growth,paired_harmonics,paired_response,paired_step_inventory,paired_first_step,paired_sonic,paired_mesh_audit}.py tests/qumond_parent_force.py|tar xf -
cp "$built/source/bin/ramses_final3d" .
cmp ramses_final3d "$parent/mc/$gas/n68/execution/ramses_final3d"
sha256sum "$parent"/stage.sha256 "$parent/mc/$gas"/n{2,68}/{artifacts,raw}.sha256 "$fixture"/{fields,stage}.sha256 "$built/inputs.sha256" > parents.sha256
mkdir -p gate/run full/run ic6 ic7
for l in 6 7;do
    parent_ic=$(realpath -e "$parent/mc/$gas/n2/ic$l")
    for field in "$parent_ic"/ic_*;do ln -s "$field" "ic$l/";done
done
# GRAFIC ic_tempb stores the fractional offset from the initial cooling model.
# The model at these cosmological parameters prints T/mu = 38.3489676217835 K.
# Use one binary32 offset for both levels and verify the actual initial energy.
/home/kjhan/miniconda3/bin/python -IB - <<'PY'
from pathlib import Path
from struct import pack, unpack
for lev in (6,7):
    root = Path(f"ic{lev}")
    with (root/"ic_deltab").open("rb") as stream:
        header = stream.read(56)
    start,nx,ny,nz = unpack("<4i",header[:16])
    assert start==48 and header[-4:]==header[:4] and (nx,ny,nz)==(2**lev,)*3
    ratio = (1.356e-2/unpack("<f",pack("<f",.02))[0]**2)/38.3489676217835
    marker = pack("<i",4*nx*ny)
    plane = marker+pack("<f",ratio-1.)*(nx*ny)+marker
    with (root/"ic_tempb").open("xb") as file:
        file.write(header)
        for z in range(nz):
            file.write(plane)
PY
for path in gate full;do
    for l in 6 7;do ln -s "$root/ic$l" "$path/ic$l";done
    if [[ "$path" == gate ]]; then n=$gate_steps;else n=$full_steps;fi
    sed -e "s/^ nstepmax=68$/ nstepmax=$n/" \
        -e "/^ cooling=.false.$/c\ cooling=.true.\n cooling_method='original'\n cooling_varmax=256.\n J21=0.\n z_reion=8.5\n delayed_cooling=.false." \
        "$parent/mc/$gas/n68/run/effective.nml" > "$path/run/effective.nml"
    for setting in "nstepmax=$n" 'hydro=.true.' 'pic=.false.' 'cosmo=.true.' 'poisson=.true.' \
      'cooling=.true.' "cooling_method='original'" 'J21=0.' 'z_reion=8.5' 'cooling_varmax=256.' \
      'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' \
      'metal=.false.' 'dust_mass_enabled=.false.' 'sink=.false.' 't_star=0.' 'rt=.false.' \
      "radiation_transport='none'" 'abort_on_mg_nonconvergence=.true.' 'use_fftw=.true.' \
      'levelmin=6' 'levelmax=7' 'ic_refmap_fixed=.true.' 'pressure_fix=.false.' \
      'slope_type=2' "riemann='hllc'";do
        grep -Fxq " $setting" "$path/run/effective.nml"
    done
    printf '%s steps=%s dt=%s\n' "$root/$path/run/effective.nml" "$n" "$dt" >> output_policy.txt
done
printf 'Short gas evolution with native thermal physics. noutput=1 at unreachable a=1.1 (z=-0.09091), tout=1e100, foutput=fbackup=1e9. Zero snapshots and backups. Compact records below 256 MiB per task. Available bytes %s.\n' "$free" >> output_policy.txt
cat output_policy.txt
sha256sum parents.sha256 output_policy.txt case.txt job.sbatch revision.txt provenance/tools/*.py tests/*.py ramses_final3d ic{6,7}/ic_tempb */run/effective.nml > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
for key in ${!RAR_@};do unset "$key";done
export RAR_SLOPE_COUNTS=1 RAR_GLOBAL_INVENTORY=1 RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_EVOLVE_DT="$dt" RAR_QUMOND_FFT_PRECOND=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_COOLING_FRW_INTEGRAL=1
for path in gate full;do
    if [[ "$path" == gate ]]; then n=$gate_steps;else n=$full_steps;grep -Fxq COOLING_CHECKED gate/COMPLETE;fi
    (cd "$path/run";srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$root/ramses_final3d" effective.nml </dev/null > run.log 2>&1)
    test -z "$(find "$path/run" \( -name '*.h5' -o -name 'output_*' -o -name 'backup_*' \) -print -quit)"
    test "$(stat -c%s "$path/run/entropy.bin")" = "$((2*290816*5*8))"
    test "$(grep -c '^\[RAR_FRW_CLOCK\]' "$path/run/run.log")" = "$((2*n))"
    env -u LD_LIBRARY_PATH PYTHONPATH="$root/tests" /home/kjhan/miniconda3/bin/python -B provenance/tools/paired_wave_cooling.py "$path" "$parent/mc/$gas/n2" "$gas" "$n" "$dt" > "$path/audit.json"
    sha256sum "$path"/{run/*,audit.json,density.npz} > "$path/artifacts.sha256"
    echo COOLING_CHECKED > "$path/COMPLETE"
done
sha256sum --status -c inputs.sha256 parents.sha256 gate/artifacts.sha256 full/artifacts.sha256
echo RAR_COOLING_PAIR_VERIFIED > COMPLETE
