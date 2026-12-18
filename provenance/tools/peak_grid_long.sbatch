#!/bin/bash
#SBATCH --job-name=rar-grid-long
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_grid_long_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_grid_long_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1;level=$2;mode=$3
out=$base/runs/peak_grid_long_$SLURM_JOB_ID
seed=$base/initial_conditions/peak_grid_long_ic_1779525
ref=$base/runs/peak_parent_qepoch_minmod_minuslong_1777188
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_grid_long.sbatch")
cd "$out";sha256sum --strict --status -c approved.sha256
test "$rev" = "$(cat revision.txt)"
mkdir claimed
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 4294967296
cmp "$seed/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_grid_long_ic_1779525/artifacts.sha256")
(cd "$seed";grep -Fxq GRID_LONG_IC_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 fields.sha256)
(cd "$ref";grep -Fxq Q100_EPOCH_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256)
cmp "$ref/effective.nml" <(git -C "$repo" show "$rev:provenance/results/peak_parent_qepoch_minmod_minuslong_1777188/effective.nml")
git -C "$repo" show "$rev:provenance/tools/peak_grid_long_nml.sh" > config.sh
bash config.sh "$level" "$mode" | cmp - effective.nml
cp "$0" job.sbatch
cp "$ref"/{ramses_final3d,executable_revisions.txt} .
ln -s "$ref/ssp" .
ln -s "$seed/ic$level" .
git -C "$repo" show "$rev:provenance/tools/peak_grid_long_check.py" > check.py
git -C "$repo" archive "$rev" provenance/tools/{g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
if [[ $mode == gate ]];then
    policy="noutput=1 aout=1.1 z=-0.091 no dumps"
else
    gate=$base/runs/peak_grid_long_$4
    (cd "$gate";grep -Fxq "GRID_LONG_VERIFIED $level gate" COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp "$gate/ramses_final3d" ramses_final3d
    cmp "$gate/effective.nml" <(sed -e 's/^ nstepmax=800$/ nstepmax=2/' -e 's/^ aout=0.020$/ aout=1.1/' effective.nml)
    policy="noutput=1 aout=.020 z=49 one dump at most 0.6 GiB"
fi
echo "$out/effective.nml level=$level $policy tout=1e100 foutput=fbackup=1e9 backups=0 free=$free budget=4294967296" >output_policy.txt
sha256sum revision.txt job.sbatch config.sh effective.nml executable_revisions.txt ramses_final3d output_policy.txt check.py provenance/tools/*.py tests/*.py ic*/ic_* ssp/* >inputs.sha256
if [[ $mode == gate && ${4:-0} != 0 ]];then
    prior=$base/runs/peak_grid_long_$4
    (cd "$prior";sha256sum --strict --status -c approved.sha256 inputs.sha256)
    cmp effective.nml "$prior/effective.nml"
    cmp ramses_final3d "$prior/ramses_final3d"
    cmp check.py "$prior/check.py"
    test -z "$(find "$prior" -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
    for f in ic*/ic_* ssp/*;do cmp "$f" "$prior/$f";done
    cp "$prior"/{rank_*.log,timing.txt} .
    echo "Audit only, original logs and timing from $prior" >> output_policy.txt
    sha256sum "$prior"/{inputs.sha256,job.sbatch,rank_*.log,timing.txt} > prior.sha256
    sed -i '/  output_policy.txt$/d' inputs.sha256
    sha256sum output_policy.txt prior.sha256 >> inputs.sha256
else
dt=.0425
flag=T
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT=$dt RAR_COOLING_FRW_INTEGRAL=1
if [[ $level == 6 ]];then export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.015625;else export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0078125;fi
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
fi
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
shopt -s nullglob
outputs=(output_*/)
extra=()
if [[ $mode == gate ]];then
    test "${#outputs[@]}" = 0
else
    test "${#outputs[@]}" = 1
    extra=(output_00001/{COMPLETE,info_00001.txt,data_00001.h5})
fi
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
awk '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!="T" || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB check.py "$level" "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 4294967296
sha256sum inputs.sha256 effective.nml revision.txt executable_revisions.txt summary.json timing.txt output_policy.txt rank_*.log "${extra[@]}" >artifacts.sha256
echo "GRID_LONG_VERIFIED $level $mode" >COMPLETE
