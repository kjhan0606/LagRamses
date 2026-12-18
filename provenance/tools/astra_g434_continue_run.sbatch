#!/bin/bash
#SBATCH --job-name=rar-g434-cont-run
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=1-18:00:00
#SBATCH --signal=USR1@7200
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_g434_continue_run_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_g434_continue_run_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
pin=5684efd369fe885aeeb410e5ed6a847fcf9ff0e2
py=/home/kjhan/miniconda3/bin/python
ref=$base/runs/qumond_g434_sources_1765640
pre=$base/runs/astra_g434_recovery_preflight_1781138
repeat=$base/runs/astra_g434_recovery_preflight_$SLURM_JOB_ID
root=$base/runs/astra_g434_continue_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_g434_continue_run.sbatch")
mkdir "$root"; cd "$root"
cp "$0" job.sbatch
echo "$rev" > revision.txt
test "$SLURM_NTASKS" = 16
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
git -C "$repo" show "$pin:provenance/tools/astra_g434_recovery_preflight.sbatch" > recheck.sbatch
git -C "$repo" show "$rev:provenance/tools/astra_g434_continue_check.py" > check.py
verify_preflight(){
    cmp "$1/job.sbatch" recheck.sbatch
    grep -Fxq "$pin" "$1/revision.txt"
    if [[ -e "$1/SKIPPED" ]];then
        (cd "$1";sha256sum --strict --status -c skipped.sha256)
        grep -Exq 'original_parent_verified|no_usable_candidate|target_already_reached' "$1/SKIPPED"
        cp "$1/SKIPPED" .
        sha256sum job.sbatch revision.txt SKIPPED > skipped.sha256
        exit 0
    fi
    grep -Fxq G434_RECOVERY_ONE_STEP_VERIFIED "$1/COMPLETE"
    test ! -e "$ref/COMPLETE"
    cmp "$1/check.py" <(git -C "$repo" show "$pin:provenance/tools/astra_g434_recovery_check.py")
    (cd "$1";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cmp "$1/ramses_final3d" "$ref/ramses_final3d"
}
verify_preflight "$pre"
check_space(){
    test "$(df -B1 --output=avail .|tail -1)" -gt $((104*1024**3))
    /usr/lpp/mmfs/bin/mmlsquota -u kjhan --block-size G scratch > quota.txt
    awk '$1=="scratch" && $3=="USR" {f=1; if(($6>0 && $6-$4<105)||($5>0 && $5-$4<105))exit 1} END{if(!f)exit 1}' quota.txt
}
check_space
# Same allocation, new directory, one measured no-output restart.
start=$(date +%s)
bash recheck.sbatch "$pin"
verify_preflight "$repeat"
elapsed=$(( $(date +%s)-start ))
cmp "$pre/candidate.json" "$repeat/candidate.json"
cp "$repeat"/{ramses_final3d,candidate.json} .
cp "$repeat/placement.txt" approved_placement.txt
git -C "$repo" archive adb3e0b9 -- tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py provenance/tools/qumond_g434_sources.py | tar xf -
ln -s "$ref"/{ic8,ic9,ic10,ic11,ic12,ssp} .
index=$(cat "$repeat/restart_id")
[[ "$index" =~ ^0000[67]$ ]]
prior=output_$index
mkdir "$prior"
ln -s "$ref/$prior"/{COMPLETE,data_$index.h5} "$prior/"
grep -Fxq "$index" "$prior/COMPLETE"
job=$(scontrol show job -o "$SLURM_JOB_ID")
end=${job#* EndTime=};end=${end%% *}
remaining=$(( $(date -d "$end" +%s) - $(date +%s) ))
"$py" -IsB check.py prepare "$pre" "$repeat" "$elapsed" "$remaining"
nstep=$("$py" -IsB -c 'import json; print(json.load(open("timing.json"))["max_step"])')
for key in "nstepmax=$nstep" "nrestart=$((10#$index))" noutput=1 aout=0.020 tout=1.0d100 foutput=$nstep fbackup=1000000000 \
        cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.true. sink_AGN=.true. agn=.true. create_sinks=.true. \
        use_mond=.true. use_fftw=.true. nsubcycle=6*1 levelmin=8 levelmax=13 abort_on_mg_nonconvergence=.true. \
        pressure_fix=.false. cooling=.true. metal=.true. haardt_madau=.true. eps_star=0.01 rt=.false. dust_mass_enabled=.false.;do
    grep -Fxq "$key" <(sed 's/^[[:space:]]*//' effective.nml)
done
printf 'Group 434 pilot %s/effective.nml restart %s. noutput=1 aout=.020 tout=1e100 fbackup=1e9 foutput=nstepmax=%s. One endpoint and possible USR1 checkpoint, each <=24 GiB (historical 15432645264 bytes), logs and repeat <=4 GiB total. Reserve 104 GiB. No backups.\n' "$root" "$index" "$nstep" | tee output_policy.txt
check_space
sha256sum job.sbatch revision.txt recheck.sbatch check.py tests/*.py provenance/tools/*.py effective.nml output_policy.txt \
    approved_placement.txt candidate.json reference.json timing.json ramses_final3d "$prior"/{COMPLETE,data_$index.h5} \
    "$pre"/{inputs.sha256,artifacts.sha256} "$repeat"/{inputs.sha256,artifacts.sha256} > inputs.sha256
"$py" -IsB -c 'import json,sys; assert json.load(open("candidate.json"))["sha256"]+"  "+sys.argv[1] in open("inputs.sha256").read().splitlines()' "$prior/data_$index.h5"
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
mkdir ready
# No rank enters RAMSES until all hosts match the repeated preflight.
srun --mpi=pmi2 --ntasks=16 --kill-on-bad-exit=1 --cpu-bind=cores --output='rank_%t.log' --error='rank_%t.log' \
    bash -ec '
    rank=$SLURM_PROCID
    host=$(hostname -s)
    grep -Fxq "$rank $host" approved_placement.txt
    touch "ready/$rank"
    for ((i=0;i<120;i++));do
        found=(ready/*)
        if (( ${#found[@]} == 16 )); then
            printf "MPI rank %s on %s\n" "$rank" "$host"
            exec "$@"
        fi
        sleep 1
    done
    exit 77' _ ./ramses_final3d effective.nml </dev/null > launcher.log 2>&1
# Only the independent afterany audit may issue a verified marker.
echo SRUN_EXIT_ZERO > launch_status
