#!/bin/bash
#SBATCH --job-name=rar-limited-qtr
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_limit_quarter_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_limit_quarter_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_limit_quarter.sbatch")
prior=$base/runs/peak_parent_lepoch_1780511
(cd "$prior";grep -Fxq LCDM100_LIMITED_HALF_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/runs/peak_limit_quarter_$SLURM_JOB_ID
cd "$out";mkdir claimed
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$prior"/{ic8,ssp} .
ln -s "$prior/shadow" shadow
(cd shadow;sha256sum --strict --status -c artifacts.sha256)
cp "$prior"/{*.py,selection.json,executable_revisions.txt,ramses_final3d} .
cp -r "$prior"/{provenance,tests} .
cmp effective.nml <(sed 's/^ nstepmax=64$/ nstepmax=128/;s/^ aexp_step_limit=0.0125$/ aexp_step_limit=0.00625/' "$prior/effective.nml")
grep -Fxq ' nstepmax=128' effective.nml
grep -Fxq ' aexp_step_limit=0.00625' effective.nml
sed -i 's/assert steps == 28 or 54 <= steps <= 58.*/assert 109 <= steps <= 115/' probe.py
grep -Fq 'assert 109 <= steps <= 115' probe.py
budget=10737418240
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt $((2*budget))
target=0.02000715729523397
limiter=1
steps=128
for field in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.false. rt=.false. \
    "radiation_transport='none'" levelmin=8 levelmax=8 nparttot=64000000 omega_m=0.315 omega_l=0.685 match_aout=.true. ngridtot=8000000 ngridmax_auto=.false. \
    'nsubcycle=2*1' 'm_refine=-1.' 'ic_refmap_fixed=.false.' "nstepmax=$steps" noutput=1 \
    "aout=$target" tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    use_mond=.false. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    "slope_type=$limiter" "riemann='hllc'" pressure_fix=.false. cooling=.true. metal=.true. sink_AGN=.false. agn=.false. smbh=.false. bondi=.false. \
    create_sinks=.false. dust_mass_enabled=.false.; do
    grep -Fxq "$field" <(sed 's/^[[:space:]]*//' effective.nml)
done
test "$(grep -c '^ initfile(' effective.nml)" = 1
echo "Fixed 100 Mpc/h gas parent, L8 LCDM slope_type=$limiter, cooling and stellar channels on, unresolved AGN, RT and dust off. $out/effective.nml nstepmax=$steps noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9. One z~49 HDF5 dump estimated 5-7 GB, no backups, budget $budget free $free." | tee output_policy.txt
sha256sum selection.json job.sbatch revision.txt executable_revisions.txt ramses_final3d effective.nml output_policy.txt *.py provenance/tools/*.py tests/*.py ic8/ic_* ssp/* "$prior/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
test "$(find . -maxdepth 1 -type d -name 'output_*' -printf '%f\n')" = output_00001
test -f output_00001/COMPLETE
test -s output_00001/data_00001.h5
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
count=$(grep -c '^PEAK_WORK ' rank_0.log)
((count>=109 && count<=115))
/home/kjhan/miniconda3/bin/python -IsB probe.py 1 work_epoch "$count" > probe.json
/home/kjhan/miniconda3/bin/python -IsB limit.py "$count" > limit.json
grep -Fq '"positive_after_kicks": true' probe.json
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -sB peak_parent_lstep.py "$target" > lcdm_summary.json
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB peak_parent_epoch.py l > summary.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
sha256sum inputs.sha256 effective.nml executable_revisions.txt summary.json lcdm_summary.json timing.txt rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > artifacts.sha256
sha256sum probe.json limit.json >> artifacts.sha256
echo LCDM100_LIMITED_QUARTER_VERIFIED > COMPLETE
