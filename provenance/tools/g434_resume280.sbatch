#!/bin/bash
#SBATCH --job-name=rar-g434-resume280
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=06:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_resume280_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_resume280_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?commit}
root=${2:?preaudited directory}
[[ $rev =~ ^[0-9a-f]{40}$ && $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/g434_resume280_[A-Za-z0-9]{8}$ ]]
test "$(realpath "$root")" = "$root"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_resume280.sbatch)
parent=/gpfs/kjhan/RAR_QUMOND/runs/g434_q279_expansion_T7GKETnq
build=$base/builds/g434_resume280_1798488
control=$base/analysis/g434_r280_check_1798499
py=/home/kjhan/miniconda3/bin/python
steps=4 cap=0.085 prior=output_00007
cd "$root";mkdir .claimed
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$SLURM_JOB_ID" >job_id
module purge
test "$SLURM_NTASKS" -eq 16
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
echo 'e1ddfde7244faa2ebb60eb6c04e1d1e251948f1ad9f7f5c68a674c90a83b8b54  effective.nml'|sha256sum --strict --status -c -
free=$(df -B1 --output=avail .|tail -1)
budget=4294967296
test "$free" -gt $((2*budget))
echo "Group 434 short restart $root/effective.nml nrestart=7 nstepmax=284 noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No new dumps or backups. Historical dump 15605397360 bytes. Logs and binary $budget bytes, free $free." >dump_policy.txt
cmp "$build/artifacts.sha256" <(show results/g434_resume280_1798488/artifacts.sha256)
cmp "$control/artifacts.sha256" <(show results/g434_r280_check_1798499/artifacts.sha256)
(cd "$build";grep -Fxq G434_RESUME280_MPI_FIXTURE_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$control";grep -Fxq G434_RESUME_CONTROL_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$parent"
 grep -Fxq 1798477 job_id
 grep -Fxq 03e6ba94cebec095a16446574f1cca22f6bac0b3 revision.txt
 grep -Fxq G434_SAVE280_DIAGNOSTIC_ONLY COMPLETE
 test ! -e FAILED
 cmp job.sbatch <(git -C "$repo" show 03e6ba94cebec095a16446574f1cca22f6bac0b3:provenance/tools/g434_q279_half.sbatch)
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 split.sha256 checkpoint.sha256
 test "$(echo output_*)" = 'output_00006 output_00007'
 test ! -L "$prior" && test ! -L "$prior/data_00007.h5" || exit 1
 grep -Fxq 00007 "$prior/COMPLETE"
 cmp split/centres.txt "$build/centres.txt")
cmp effective.nml <(sed -e 's/^ nrestart=6$/ nrestart=7/' -e 's/^ foutput=280$/ foutput=1000000000/' "$parent/effective.nml")
cp "$build/ramses_final3d" .
cp "$parent"/split/{centres.txt,reference.json} .
cp "$parent"/{check.py,g434_qwork.py} .
cp "$control/compare.py" .
cmp compare.py <(show tools/g434_resume_compare.py)
git -C "$repo" archive adb3e0b9 -- tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py provenance/tools/qumond_g434_sources.py | tar xf -
for f in tests/*.py provenance/tools/*.py;do cmp "$f" "$parent/$f";done
mkdir "$prior"
ln -s "$parent/$prior"/{COMPLETE,data_00007.h5} "$prior/"
ln -s "$parent"/{ic8,ic9,ic10,ic11,ic12,ssp} .
test "$(realpath ssp)" = "$(realpath "$base/runs/qumond_g434_sources_1763309/ssp")"
sha256sum job.sbatch revision.txt job_id dump_policy.txt effective.nml ramses_final3d centres.txt reference.json *.py tests/*.py provenance/tools/*.py \
    "$parent"/{artifacts,checkpoint,inputs,split}.sha256 "$build/artifacts.sha256" "$control/artifacts.sha256" "$prior"/{COMPLETE,data_00007.h5} >inputs.sha256
grep -Fxf <(grep '  output_00007/data_00007.h5$' "$parent/checkpoint.sha256") inputs.sha256
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT="$cap" RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.000244140625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.000244140625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_COOLING_LEVEL_SUMMARY=1
srun --mpi=pmi2 --ntasks=16 --cpu-bind=cores --output='rank_%t.log' --error='rank_%t.log' \
    bash -c 'printf "MPI rank %s on %s\n" "$SLURM_PROCID" "$(hostname -s)"; exec "$@"' _ \
    ./ramses_final3d effective.nml </dev/null > launcher.log 2>&1
shopt -s nullglob
outputs=(output_* backup_*)
test "${outputs[*]}" = "$prior"
test "$(stat -c %s -- * "tests"/* "provenance/tools"/* "$prior"/* | awk '{s+=$1}END{print s+0}')" -lt "$budget"
awk '/^MPI rank / {print $3,$5}' rank_*.log|sort -n > placement.txt
diff -u <(seq 0 15) <(cut -d ' ' -f1 placement.txt)
test "$(awk '{print $2}' placement.txt|sort -u|wc -l)" -eq "$SLURM_JOB_NUM_NODES"
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
if grep -Eiq 'ERROR:|FATAL:|NaN/Inf detected|failed to converge|did not converge|composite .*failed|nonpositive raw|neg(_cells)?= *[1-9]' rank_*.log;then exit 1;fi
env -u LD_LIBRARY_PATH PYTHONPATH="$root/tests" "$py" -Bs provenance/tools/qumond_g434_sources.py audit rank_0.log \
    --adaptive --expected-steps "$steps" --timestep-cap "$cap" --resume-from reference.json > summary.json
env -u LD_LIBRARY_PATH "$py" -IsB compare.py "$parent" >comparison.json
sha256sum --strict --status -c inputs.sha256
(cd "$parent";sha256sum --strict --status -c artifacts.sha256 split.sha256)
sha256sum job.sbatch revision.txt effective.nml inputs.sha256 summary.json comparison.json placement.txt launcher.log rank_*.log >artifacts.sha256
echo G434_RESTART_OVERLAP_MEASURED >COMPLETE
