#!/bin/bash
# Restore with the exact binary that produced each q_PP HDF5 file.
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
root=$base/runs/peak_qpp_p3_resume_${model}_$SLURM_JOB_ID
parent_rev=e797299bb97274b509d4762aff420380249af955
case $model in
    q) ranks=16; id=1793174; build=1793072; step=9; check=peak_dual_resume; arg=--native-p3 ;;
    l) ranks=8; id=1793175; build=1791971; step=10; check=peak_qpp_restart; arg=p3 ;;
    *) exit 2 ;;
esac
test "$SLURM_NTASKS" = "$ranks"
prior=$base/runs/peak_qpp_p3_epoch_${model}_$id
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_resume_$model.sbatch")
cd "$root"
grep -Fxq "$SLURM_JOB_ID $rev $model" AUDITED
mkdir claimed
trap 'echo "Failure at $LINENO" > FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_resume.sh" >runner.sh
git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_resume_deck.sh" >deck.sh
git -C "$repo" show "$rev:provenance/tools/$check.py" >audit.py
git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_units.py" >units.py
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" >cooling.sh
free=$(df -B1 --output=avail .|tail -1)
(( free > 2147483648 ))
(cd "$prior"
 grep -Fxq "QPP_P3_EPOCH_VERIFIED $model" COMPLETE
 grep -Fxq "$parent_rev" revision.txt
 cmp job.sbatch <(git -C "$repo" show "$parent_rev:provenance/tools/peak_qpp_p3_epoch_$model.sbatch")
 cmp runner.sh <(git -C "$repo" show "$parent_rev:provenance/tools/peak_qpp_early.sh")
 cmp site.json <(git -C "$repo" show "$rev:provenance/results/peak_qpp_zoom_1790373/summary.json")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
cmp effective.nml <(bash deck.sh "$model" <"$prior/effective.nml")
sha256sum --strict --status -c staged.sha256
for key in nrestart=1 nstepmax=$step noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    levelmin=8 levelmax=22 rar_birth_level=22 rar_early_gas_refine=.true. rar_birth_cut=0.5 'nsubcycle=15*1' \
    'informat="hdf5"' abort_on_mg_nonconvergence=.true. use_fftw=.true. maxiter_fine=100 \
    hydro=.true. cosmo=.true. pic=.true. poisson=.true. cooling=.true. metal=.true. haardt_madau=.true. \
    agn=.true. sink=.true. sink_AGN=.true. smbh=.true. eps_star=0.01 rt=.false. dust_mass_enabled=.false.;do
    grep -Fxq "$key" <(sed 's/^[[:space:]]*//' effective.nml)
done
cp "$prior/summary.json" parent.json
cp "$prior"/{stellar.json,site.json,ramses_final3d} .
git -C "$repo" show "$rev:provenance/results/peak_${model}mpi_build_${build}/${build}_artifacts.sha256" |
    sed -n 's|  source/bin/ramses_final3d$|  ramses_final3d|p' | sha256sum --strict --status -c -
mkdir output_00001
for f in COMPLETE data_00001.h5 info_00001.txt;do
    test -s "$prior/output_00001/$f"
    ln -s "$prior/output_00001/$f" "output_00001/$f"
done
for f in ic{8..14} ssp;do ln -s "$prior/$f" .;done
extra=()
if [[ $model == q ]];then
    cp "$prior"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
    cp "$prior/rank_0.log" reference.log
    extra=(reference.log)
fi
echo "q_PP $model restart through step $step $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9 zero new dumps or backups budget=2147483648 free=$free" >output_policy.txt
sha256sum job.sbatch *.sh revision.txt AUDITED staged.sha256 effective.nml output_policy.txt ramses_final3d \
    *.py *.json ssp/* "${extra[@]}" "$prior"/{artifacts,full}.sha256 > inputs.sha256
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_HDF5_PRESERVE_HILBERT=1
if [[ $model == q ]];then
    export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
    export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
    export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
    export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1 RAR_QUMOND_SECANT_GUESS=1
    export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
    export RAR_QUMOND_SEQUENTIAL_SEED=1
    export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.000000476837158203125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.000000476837158203125
else
    export RAR_COOLING_LEVEL_SUMMARY=1 RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
    export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
    export RAR_BASE_TREE_AUDIT=1 RAR_MERGED_AGN_INVENTORY=1
fi
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --distribution=block:block \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } >launcher.log 2>timing.txt
bash cooling.sh . "$ranks"
for f in rank_*.log;do
    if grep -Eaiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' "$f";then exit 1;fi
done
shopt -s nullglob
outputs=(output_[0-9]*) backups=(backup_*)
test "${#outputs[@]}" = 1
test "${#backups[@]}" = 0
test -L output_00001/data_00001.h5
unset LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
"$py" -sB audit.py "$arg" > summary.json
"$py" -IsB units.py "$model" > checkpoint_units.json
"$py" -IsB -c 'from pathlib import Path; assert sum(f.stat().st_size for f in Path(".").iterdir() if f.is_file()) < 2**31'
sha256sum --strict --status -c inputs.sha256
(cd "$prior";sha256sum --strict --status -c full.sha256)
sha256sum rank_*.log > logs.sha256
sha256sum job.sbatch revision.txt *.sh AUDITED staged.sha256 effective.nml output_policy.txt inputs.sha256 timing.txt logs.sha256 *.json > artifacts.sha256
echo "QPP_P3_RESUME_VERIFIED $model" > COMPLETE
