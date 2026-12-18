#!/bin/bash
#SBATCH --job-name=rar-g434-rec-step
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_g434_recovery_preflight_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_g434_recovery_preflight_%j.err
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
receipt=$base/analysis/g434_recovery_audit_1781009
py=/home/kjhan/miniconda3/bin/python
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_g434_recovery_preflight.sbatch")
root=$base/runs/astra_g434_recovery_preflight_${SLURM_JOB_ID:?}
mkdir "$root"; cd "$root"
cp "$0" job.sbatch
echo "$rev" > revision.txt
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
skip_preflight() {
    echo "$1" | tee SKIPPED
    sha256sum job.sbatch revision.txt SKIPPED > skipped.sha256
    exit 0
}
test "$SLURM_NTASKS" -eq 16
test -d "$receipt"
cmp "$receipt/job.sbatch" <(git -C "$repo" show c2936c6d:provenance/tools/g434_recovery_audit.sbatch)
grep -Fxq c2936c6d "$receipt/revision.txt"
if grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED "$ref/COMPLETE" 2>/dev/null; then
    grep -Fxq ORIGINAL_PARENT_VERIFIED "$receipt/COMPLETE"
    skip_preflight original_parent_verified
fi
test ! -e "$ref/COMPLETE"
test -s "$receipt/candidate.json"
if [[ ! -e "$receipt/COMPLETE" ]];then
    "$py" -IsB -c 'import json,sys; assert json.load(open(sys.argv[1]))["status"]=="no_usable_candidate"' "$receipt/candidate.json"
    skip_preflight no_usable_candidate
fi
grep -Fxq G434_RESTART_CANDIDATE_IDENTIFIED "$receipt/COMPLETE"
(cd "$receipt"; grep -Eq '^[0-9a-f]{64}  candidate.json$' artifacts.sha256; sha256sum --strict --status -c artifacts.sha256)
cmp "$receipt/audit.py" <(git -C "$repo" show c2936c6d:provenance/tools/g434_recovery_audit.py)
cp "$receipt"/{candidate.json,audit.py} .
budget=2147483648
free=$(df -B1 --output=avail . | tail -1)
test "$free" -gt $((2*budget))
# Replay the independently pinned receipt, including its full HDF5 hash.
"$py" -IsB audit.py "$ref" replay.json > replay.log
cmp candidate.json replay.json
(cd "$ref"
    echo '63da3b16a47557c278256839b125a93bd47d5a7509255597cc73f4e447f67cb5  inputs.sha256' | sha256sum --strict --status -c -
    sha256sum --strict --status -c inputs.sha256 parents.sha256)
(cd "$build"; sha256sum --strict --status -c artifacts.sha256)
(cd "$stage";grep -Fxq G434_QUMOND_COUPLED_INPUTS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 parents.sha256)
cmp "$ref/ramses_final3d" "$build/ramses_final3d"
git -C "$repo" show "$rev:provenance/tools/astra_g434_recovery_check.py" > check.py
git -C "$repo" archive adb3e0b9 -- tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py provenance/tools/qumond_g434_sources.py | tar xf -
"$py" -IsB check.py prepare
if [[ -f SKIPPED ]];then grep -Fxq target_already_reached SKIPPED; skip_preflight target_already_reached; fi
index=$(cat restart_id)
[[ "$index" =~ ^0000[67]$ ]]
prior=output_$index
test -L "$prior/data_$index.h5"
test -f "$prior/COMPLETE"
ln -s "$ref"/{ic8,ic9,ic10,ic11,ic12,ssp} .
test "$(realpath ssp)" = "$(realpath "$stage/ssp")"
for lvl in 8 9 10 11 12; do
    for field in ic_deltab ic_velb{x,y,z} ic_pvar_0000{1,2,3} ic_refmap; do
        test "$(realpath "ic$lvl/$field")" = "$(realpath "$stage/ic$lvl/$field")"
    done
done
cp "$ref/ramses_final3d" .
cmp ramses_final3d "$ref/ramses_final3d"
nstep=$("$py" -IsB -c 'import json; print(json.load(open("reference.json"))["final_coarse_step"]+1)')
for key in "nstepmax=$nstep" "nrestart=$((10#$index))" noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
        cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.true. sink_AGN=.true. agn=.true. create_sinks=.true. \
        use_mond=.true. use_fftw=.true. nsubcycle=6*1 levelmin=8 levelmax=13 abort_on_mg_nonconvergence=.true. \
        pressure_fix=.false. cooling=.true. metal=.true. haardt_madau=.true. eps_star=0.01 rt=.false. dust_mass_enabled=.false.;do
    grep -Fxq "$key" <(sed 's/^[[:space:]]*//' effective.nml)
done
printf 'Group 434 diagnostic only, %s/effective.nml. nrestart=%d nstepmax=%d. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9; zero new dumps or backups. Linked prior only, historical dump 15432645264 bytes. Log budget %d bytes, free %d.\n' \
    "$root" "$((10#$index))" "$nstep" "$budget" "$free" | tee output_policy.txt
sha256sum job.sbatch revision.txt audit.py check.py tests/*.py provenance/tools/*.py effective.nml output_policy.txt \
    candidate.json replay.json reference.json ramses_final3d "$receipt/artifacts.sha256" "$ref/inputs.sha256" \
    "$stage/artifacts.sha256" "$build/artifacts.sha256" "$prior"/{COMPLETE,data_$index.h5} > inputs.sha256
"$py" -IsB -c 'import json,sys; c=json.load(open("candidate.json")); assert c["sha256"]+"  "+sys.argv[1] in open("inputs.sha256").read().splitlines()' "$prior/data_$index.h5"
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
srun --mpi=pmi2 --ntasks=16 --cpu-bind=cores --output='rank_%t.log' --error='rank_%t.log' \
    bash -c 'printf "MPI rank %s on %s\n" "$SLURM_PROCID" "$(hostname -s)"; exec "$@"' _ \
    ./ramses_final3d effective.nml </dev/null > launcher.log 2>&1
test "$(find . -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -printf '%f\n')" = "$prior"
test "$(du -sb .|cut -f1)" -lt "$budget"
awk '/^MPI rank / {print $3,$5}' rank_*.log|sort -n > placement.txt
diff -u <(seq 0 15) <(cut -d ' ' -f1 placement.txt)
test "$(awk '{print $2}' placement.txt|sort -u|wc -l)" -eq "$SLURM_JOB_NUM_NODES"
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
if grep -Eiq 'ERROR:|FATAL:|NaN/Inf detected|failed to converge|did not converge|Native composite .*failed|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
env -u LD_LIBRARY_PATH PYTHONPATH="$root/tests" "$py" -Bs provenance/tools/qumond_g434_sources.py audit rank_0.log \
    --adaptive --expected-steps 1 --timestep-cap 0.085 --resume-from reference.json > summary.json
env -u LD_LIBRARY_PATH "$py" -IsB check.py verify
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json recovery.json launcher.log placement.txt rank_*.log > artifacts.sha256
echo G434_RECOVERY_ONE_STEP_VERIFIED > COMPLETE
