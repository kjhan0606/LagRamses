#!/bin/bash
#SBATCH --job-name=rar-n160
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=22:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_n160_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_n160_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND/runs
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
site=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_n160.sbatch")
root=$base/peak_n160_$SLURM_JOB_ID
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
test "$SLURM_NTASKS" = 16
grep -Fxq "$SLURM_JOB_ID" AUDITED
grep -Fxq "$rev" revision.txt
grep -Fxq "$site" site.txt
cp "$0" job.sbatch
case $site in
    l_PP)
        n=$base/peak_dual_newton_1782256
        q=$base/peak_dual_series_1782177
        nflag=REFERENCE_NEWTON_VERIFIED
        qflag=REFERENCE_SERIES_VERIFIED
        nrev=7fae8c08aae534bc68b3718eb797057e72e92d0e
        qrev=d7d2908051ca9bb715280b9267cb2e5d8a65b007
        exe=587739a928dfcadb3cb3a1a77084962770e6c91ac08b66bfa7c9b662d962d74d ;;
    q_PP)
        n=$base/peak_qpp_early_n_1790597
        q=$base/peak_qpp_early_q_1790529
        nflag='QPP_EARLY_VERIFIED n'
        qflag='QPP_EARLY_VERIFIED q'
        nrev=a46255937056eefe02a3026010538e2385d858c3
        qrev=5a141a311a4a8621474941bea49ddac3d6a94ed8
        exe=3ca75dc6d5ce5e2081f82a9b12ec4dfbac16447bd3d6a1366fd566f32d012e1f ;;
    *) exit 2 ;;
esac
for m in q n;do
    flag=${m}flag
    source_rev=${m}rev
    (cd "${!m}"
     grep -Fxq "${!flag}" COMPLETE
     grep -Fxq "${!source_rev}" revision.txt
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
done
test "$(grep -c '  ic[0-9]' "$n/inputs.sha256")" = 70
cmp <(grep -E '  (ic[0-9]|ssp/|ramses_final3d$)' "$q/inputs.sha256" | sort) \
    <(grep -E '  (ic[0-9]|ssp/|ramses_final3d$)' "$n/inputs.sha256" | sort)
sed 's/^ use_mond=\.true\.$/ use_mond=.false./' "$q/effective.nml" | cmp - "$n/effective.nml"
sed 's/^ nstepmax=9$/ nstepmax=161/;s/^ foutput=8$/ foutput=160/' "$n/effective.nml" | cmp - effective.nml
echo '5ce2c88c31beb2c81a722575e1736b7992a5ac20e40a766bc3d0802d42cb4f20  effective.nml' | sha256sum --strict --status -c -
budget=$((32*1024**3))
free=$(df -B1 --output=avail . | tail -1)
((free > budget))
echo "$site Newtonian baryons $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=160 fbackup=1e9 nstepmax=161. One step-160 dump 12-16 GiB, no backup, budget=$budget free=$free" >output_policy.txt
cp "$n"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,baseline.json,ramses_final3d} .
echo "$exe  ramses_final3d" | sha256sum --strict --status -c -
cp "$n/summary.json" prefix.json
cp "$q/summary.json" qumond.json
for name in ic{8..14} ssp;do ln -s "$n/$name" .;done
git -C "$repo" show "$rev:provenance/tools/peak_dual_newton.py" >audit.py
git -C "$repo" show "$rev:provenance/tools/peak_dual_series.py" >peak_dual_series.py
sha256sum revision.txt site.txt effective.nml job.sbatch output_policy.txt ramses_final3d *.py *.json \
    ic*/ic_* ssp/* "$n"/{inputs,artifacts,full}.sha256 "$q"/{inputs,artifacts,full}.sha256 >inputs.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
mpi=(srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1)
TIMEFORMAT='elapsed_seconds=%R'
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1
# poisson_commons requires use_mond for sequential seeding. Both
# audits reject any birth or sink activity in this early comparison.
export RAR_QUMOND_SEQUENTIAL_SEED=0
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_QUMOND_SECANT_GUESS=1 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0001220703125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0001220703125
{ time "${mpi[@]}" --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
shopt -s nullglob
outputs=(output_[0-9]*) backups=(backup_*) logs=(rank_*.log)
test "${#outputs[@]}" = 1
test "${outputs[0]}" = output_00001
test "${#backups[@]}" = 0
test "${#logs[@]}" = "$SLURM_NTASKS"
test -f output_00001/COMPLETE
for f in "${logs[@]}";do
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$f";then exit 1;fi
done

unset LD_LIBRARY_PATH
grep -Eq 'RAR_COMPOSITE_MODEL_V1[[:space:]]+F[[:space:]]+0' rank_0.log
"$py" -sB audit.py >summary.json
"$py" -IsB - "$budget" <<'PY'
from pathlib import Path
import json, math, sys
s=json.loads(Path("summary.json").read_text())
assert s["checkpoint_step"]==160 and s["steps"]==161
assert math.isclose(s["aexp"][159],0.011699877790578905,rel_tol=1.e-11)
assert sum(f.stat().st_size for d in (".","output_00001") for f in Path(d).iterdir()
           if not f.is_symlink() and f.is_file()) < int(sys.argv[1])
PY
sha256sum --strict --status -c inputs.sha256
sha256sum rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} >full.sha256
sha256sum job.sbatch site.txt revision.txt effective.nml output_policy.txt inputs.sha256 timing.txt full.sha256 *.json >artifacts.sha256
echo "NEWTON_STEP160_VERIFIED $site" >COMPLETE
