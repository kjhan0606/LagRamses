#!/bin/bash
#SBATCH --job-name=rar-g434-uniform
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_uniform_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_uniform_pair_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full source revision}
script=provenance/tools/g434_uniform_pair
gravity=${2:-qumond}
case "$gravity" in
    qumond) mond=.true.;;
    newton) mond=.false.;;
    *) exit 2;;
esac
cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
prior=$base/runs/g434_qumond_parent_target_1766830
(cd "$prior"
 grep -Fxq G434_QUMOND_PARENT_TARGET_VERIFIED COMPLETE
 test "$(cat revision.txt)" = c2423a8327b5671c54d0c33181c022490391fa15
 cmp inputs.sha256 <(git -C "$repo" show "$rev:provenance/results/g434_qumond_parent_target_1766830/inputs.sha256")
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
budget=17179869184
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt "$budget"
out=$base/runs/g434_uniform_pair_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$prior/ramses_final3d" .
ln -s "$prior/ssp" ssp
ln -s "$prior/ic8" ic8
sed -e "s/^ use_mond=.true.$/ use_mond=$mond/" -e 's/^ nstepmax=600$/ nstepmax=74/' -e 's/^ noutput=1$/ noutput=2/' \
    -e 's/^ aout=0.020$/ aout=0.01046,0.01150/' -e 's/^ tout=1.0d100$/ tout=2*1.0d100/' "$prior/effective.nml" > effective.nml
for field in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.false. rt=.false. \
    "radiation_transport='none'" levelmin=8 levelmax=9 ngridtot=8000000 ngridmax_auto=.false. \
    'nsubcycle=2*1' 'm_refine=-1.' 'ic_refmap_fixed=.false.' nstepmax=74 noutput=2 \
    'aout=0.01046,0.01150' 'tout=2*1.0d100' foutput=1000000000 fbackup=1000000000 \
    "use_mond=$mond" use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    "riemann='hllc'" pressure_fix=.false. cooling=.true. metal=.true. sink_AGN=.false. agn=.false. smbh=.false. bondi=.false. \
    create_sinks=.false. dust_mass_enabled=.false.; do
    grep -Fxq "$field" <(sed 's/^[[:space:]]*//' effective.nml)
done
test "$(grep -c '^ initfile(' effective.nml)" = 1
echo "Matched uniform $gravity baryon control, 72 steps with cap 74, fixed 256^3, sink and AGN disabled on coarse grid.
effective_namelist=$out/effective.nml
noutput=2 aout=0.01046,0.01150 tout=2*1e100 foutput=fbackup=1e9
Two dumps estimated 3629317024 bytes each, 7258634048 total, no backups
budget_bytes=$budget free_bytes=$free" | tee output_policy.txt
git -C "$repo" archive "$rev" provenance/tools/{g434_uniform_pair,g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
sha256sum job.sbatch revision.txt ramses_final3d effective.nml output_policy.txt provenance/tools/*.py tests/*.py \
    "$prior/inputs.sha256" "$prior/artifacts.sha256" ic8/ic_* ssp/* > inputs.sha256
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
outputs=(output_[0-9]*)
test "${outputs[*]}" = "output_00001 output_00002"
for n in 00001 00002;do
    test -f "output_$n/COMPLETE"
    test "$(stat -c %s output_$n/data_$n.h5)" -lt "$((budget/2))"
done
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB "$script.py" "$gravity" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json timing.txt rank_*.log output_*/{COMPLETE,data_*.h5,info_*.txt} > artifacts.sha256
echo G434_UNIFORM_PAIR_VERIFIED > COMPLETE
