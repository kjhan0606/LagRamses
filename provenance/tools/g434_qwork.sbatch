#!/bin/bash
#SBATCH --job-name=rar-g434-qwork
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=05:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_qwork_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_qwork_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?commit}
ref=$base/runs/qumond_g434_sources_1765640
build=$base/builds/qumond_g434_fft_1764118
stage=$base/runs/qumond_g434_sources_1763309
receipt=$base/analysis/g434_q279_audit_1794323
py=/home/kjhan/miniconda3/bin/python
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_qwork.sbatch")
root=${2:?preaudited directory}
[[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/g434_qwork_[A-Za-z0-9]{8}$ ]]
test "$(realpath "$root")" = "$root"
cd "$root"
mkdir .claimed
trap 'touch FAILED' ERR
echo "6ec50f76390b62db81666777779f7fe68ee378fd40174b0f221504bf490ed1b2  effective.nml" | sha256sum --strict --status -c -
echo "$SLURM_JOB_ID" >job_id
cp "$0" job.sbatch
echo "$rev" > revision.txt
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
test "$SLURM_NTASKS" -eq 16
test ! -e "$ref/COMPLETE"
grep -Fxq G434_Q276_DIAGNOSTIC_INPUT_ONLY "$receipt/COMPLETE"
grep -Fxq d8b4b8befc858919ea8b1b60179a519eee40c008 "$receipt/revision.txt"
(cd "$receipt"; sha256sum --strict --status -c artifacts.sha256 sources.sha256 checkpoint.sha256)
cmp "$receipt/checkpoint.sha256" <(git -C "$repo" show "$rev:provenance/results/g434_q276_1793793/checkpoint.sha256")
cmp "$receipt/audit.py" <(git -C "$repo" show "$rev:provenance/tools/g434_q279_audit.py")
cp "$receipt"/{failure.json,reference.json,check.py} .
git -C "$repo" show "$rev:provenance/tools/g434_qwork.py" >verify.py
budget=4294967296
free=$(df -B1 --output=avail . | tail -1)
test "$free" -gt $((2*budget))
(cd "$ref"
    echo '63da3b16a47557c278256839b125a93bd47d5a7509255597cc73f4e447f67cb5  inputs.sha256' | sha256sum --strict --status -c -
    sha256sum --strict --status -c inputs.sha256 parents.sha256)
(cd "$build"; sha256sum --strict --status -c artifacts.sha256)
(cd "$stage";grep -Fxq G434_QUMOND_COUPLED_INPUTS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 parents.sha256)
cmp "$ref/ramses_final3d" "$build/ramses_final3d"
index=00006
prior=output_$index
mkdir "$prior"
ln -s "$ref/$prior"/{COMPLETE,data_00006.h5} "$prior/"
ln -s "$ref"/{ic8,ic9,ic10,ic11,ic12,ssp} .
test "$(realpath ssp)" = "$(realpath "$stage/ssp")"
for lvl in 8 9 10 11 12; do
    for field in ic_deltab ic_velb{x,y,z} ic_pvar_0000{1,2,3} ic_refmap; do
        test "$(realpath "ic$lvl/$field")" = "$(realpath "$stage/ic$lvl/$field")"
    done
done
probe=$base/builds/g434_qwork_1794350
(cd "$probe"
 grep -Fxq G434_QWORK_FIXTURE_VERIFIED COMPLETE
 grep -Fxq 0cfcce87319e7f20595dfe7487c3737cd78b69ed revision.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256
 cmp work.f90 <(git -C "$repo" show "$rev:provenance/tools/g434_qwork.f90"))
(cd "$ref";sha256sum --strict --status -c "$probe/original.sha256")
cp "$probe/ramses_final3d" .
cmp ramses_final3d "$probe/ramses_final3d"
"$py" -IsB - "$probe/test.log" <<'PY'
import sys
from pathlib import Path
sys.path.insert(0, '.')
from verify import parse
row = parse(Path(sys.argv[1]).read_text().splitlines()[0])
assert row['bad'] == [0, 1, 1] and row['internal'] == [2, -.125, -.125] and row['passive'] == .875
assert row['error'] == 0
PY
nstep=280
for key in "nstepmax=$nstep" "nrestart=$((10#$index))" noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
        cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.true. sink_AGN=.true. agn=.true. create_sinks=.true. \
        use_mond=.true. use_fftw=.true. nsubcycle=6*1 levelmin=8 levelmax=13 abort_on_mg_nonconvergence=.true. \
        pressure_fix=.false. cooling=.true. metal=.true. haardt_madau=.true. eps_star=0.01 rt=.false. dust_mass_enabled=.false.;do
    grep -Fxq "$key" <(sed 's/^[[:space:]]*//' effective.nml)
done
printf 'Group 434 diagnostic only, %s/effective.nml. nrestart=%d nstepmax=%d. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9; zero new dumps or backups. Linked prior only, historical dump 15605397360 bytes. Log budget %d bytes, free %d.\n' \
    "$root" "$((10#$index))" "$nstep" "$budget" "$free" | tee output_policy.txt
sha256sum job.sbatch revision.txt verify.py check.py effective.nml output_policy.txt \
    "$probe/artifacts.sha256" failure.json job_id reference.json ramses_final3d "$receipt/artifacts.sha256" "$ref/inputs.sha256" \
    "$stage/artifacts.sha256" "$build/artifacts.sha256" "$prior"/{COMPLETE,data_$index.h5} > inputs.sha256
cmp "$prior/COMPLETE" "$ref/$prior/COMPLETE"
grep -Fxq "2b6d4c00ad16044440b1af234c3e299719549b84f402391b6ddd51c38c85f637  $prior/data_00006.h5" inputs.sha256
test "$(df -B1 --output=avail .|tail -1)" -gt $((2*budget))
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.085 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.000244140625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.000244140625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_COOLING_LEVEL_SUMMARY=1
status=0
srun --mpi=pmi2 --ntasks=16 --cpu-bind=cores --output='rank_%t.log' --error='rank_%t.log' \
    bash -c 'printf "MPI rank %s on %s\n" "$SLURM_PROCID" "$(hostname -s)"; exec "$@"' _ \
    ./ramses_final3d effective.nml </dev/null > launcher.log 2>&1 || status=$?
echo "$status" >application_exit.txt
shopt -s nullglob
outputs=(output_* backup_*)
test "${outputs[*]}" = "$prior"
test "$(stat -c %s -- * "$prior"/* | awk '{s+=$1}END{print s+0}')" -lt "$budget"
awk '/^MPI rank / {print $3,$5}' rank_*.log|sort -n > placement.txt
diff -u <(seq 0 15) <(cut -d ' ' -f1 placement.txt)
test "$(awk '{print $2}' placement.txt|sort -u|wc -l)" -eq "$SLURM_JOB_NUM_NODES"
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
# MPI can abort after the negative cell. Preserve the terminal failure.
env -u LD_LIBRARY_PATH "$py" -IsB verify.py "$status" > diagnosis.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 observed.json application_exit.txt diagnosis.txt launcher.log placement.txt rank_*.log > artifacts.sha256
echo G434_QWORK_FAILURE_REPRODUCED > DIAGNOSTIC_ONLY
exit "$status"
