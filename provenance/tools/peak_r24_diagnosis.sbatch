#!/bin/bash
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=8G
#SBATCH --time=16:00:00
#SBATCH --job-name=rar-r24-diagnosis
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_r24_diagnosis_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_r24_diagnosis_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
old=$base/runs/peak_origin9_q_ytSFpPkT
gate=$base/runs/peak_tag9_q_tYvq2BUr
guard=$base/builds/peak_face_guard_1918940
py=/home/kjhan/miniconda3/bin/python
rev=$1
out=$2
digest=$3
[[ $rev =~ ^[0-9a-f]{40}$ && $digest =~ ^[0-9a-f]{64}$ && $SLURM_NTASKS == 16 ]]
[[ $out =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_r24_diagnosis_[a-zA-Z0-9]{8}$ ]]
test "$(realpath "$out")" = "$out"
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show peak_r24_diagnosis.sbatch)
cd "$out"
mkdir claimed
trap 'touch "$out/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$SLURM_JOB_ID" >jobid.txt
show peak_r24_diagnosis.py >diagnose.py
show astra_check_cooling_logs.sh >cooling.sh
echo "$digest  staged.sha256" | sha256sum --strict --status -c -
sha256sum --strict --status -c staged.sha256
df -B1 --output=avail . | tail -1 >free_bytes.txt
(( $(cat free_bytes.txt) > 1073741824 ))
grep -Fxq 1894369 "$old/jobid.txt"
grep -Fq 'task 11: Exited with exit code 128' "$old/timing.txt"
grep -Fxq 'low order direction failed' "$old/rank_11.log"
test ! -e "$old/COMPLETE"
grep -Fxq 'PEAK_FACE_MPI_GUARD_VERIFIED' "$guard/COMPLETE"
grep -Fxq 'Z9_RADIAL_GATE_VERIFIED q r24' "$gate/COMPLETE"
(cd "$guard"; sha256sum --strict --status -c artifacts.sha256)
(cd "$gate"; sha256sum --strict --status -c artifacts.sha256 logs.sha256)
cmp "$old/origin.json" "$gate/origin.json"
cmp pilot/effective.nml "$gate/effective.nml"
cmp replay/effective.nml <(sed 's/^ nstepmax=2$/ nstepmax=1432/' pilot/effective.nml)
awk '$2~/^(ic8|ssp)\//' "$old/inputs.sha256" >hydro.sha256
test "$(wc -l <hydro.sha256)" = 12
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 FORT_BUFFERED=FALSE
TIMEFORMAT='elapsed_seconds=%R'
shopt -s nullglob
for arm in pilot replay; do
    cd "$out/$arm"
    ln -s "$old/ic8" ic8
    ln -s "$guard/ramses_final3d" ramses_final3d
    ln -s "$old/ssp" ssp
    sha256sum --strict --status -c ../hydro.sha256
    ls -ld ic8 ssp ramses_final3d
    export PHASE0_YIELD_TABLE="$PWD/ssp/phase0_yields.dat"
    export PHASE0_SNIA_RUNTIME_CONTRACT="$PWD/ssp/snia_effective_ssp_runtime.nml"
    rc=0
    { time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
      --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } \
        >launcher.log 2>timing.txt || rc=$?
    echo "$rc" >launcher_exit.txt
    files=(output_* backup_*)
    test "${#files[@]}" = 0
    bash ../cooling.sh . 16
    grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
    grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
    awk '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!="T" || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
    if [[ $arm == pilot || $rc == 0 ]]; then
        test "$rc" = 0
        for log in rank_*.log; do
            if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' "$log"; then
                echo "Invalid solver state in $arm/$log" >&2
                false
            fi
        done
    fi
    sha256sum --strict --status -c ../hydro.sha256
    cd "$out"
    if [[ $arm == pilot ]]; then
        env -u LD_LIBRARY_PATH "$py" -IsB diagnose.py gate "$gate" >gate.json
    else
        env -u LD_LIBRARY_PATH "$py" -IsB diagnose.py "$rc" >diagnosis.json
    fi
done
sha256sum --strict --status -c staged.sha256
sha256sum job.sbatch revision.txt jobid.txt policy.txt staged.sha256 free_bytes.txt \
  diagnose.py cooling.sh hydro.sha256 gate.json diagnosis.json \
  {pilot,replay}/{effective.nml,rank_*.log,launcher.log,timing.txt,launcher_exit.txt} >artifacts.sha256
stat -c %s * {pilot,replay}/* | awk '{s+=$1} END{exit !(s>0 && s<1073741824)}'
cat diagnosis.json
echo R24_DIAGNOSIS_ONLY >COMPLETE
