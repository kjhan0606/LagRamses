#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_gate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_gate_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
branch=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_reference_gate.sbatch")
case "$branch" in
    q) prior=peak_nfixed_gate_1780498;test "$SLURM_NTASKS" = 16;;
    l) prior=peak_parent_lepoch_1780511;test "$SLURM_NTASKS" = 8;;
    *) exit 2;;
esac
seed=$base/initial_conditions/peak_reference_ic_1781020
cmp "$seed/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_reference_ic_1781020/artifacts.sha256")
(cd "$seed";grep -Fxq PAIRED_REFERENCE_FIELDS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/runs/peak_reference_gate_$SLURM_JOB_ID
cd "$out";mkdir claimed
trap 'touch FAILED' ERR
sha256sum -c --strict --status staged.sha256
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" > revision.txt
src=$base/runs/$prior
cmp "$src/inputs.sha256" <(git -C "$repo" show "$rev:provenance/results/$prior/inputs.sha256")
(cd "$src";sha256sum -c --strict --status inputs.sha256)
cp "$src"/{ramses_final3d,executable_revisions.txt} .
ln -s "$src/ssp" .
mkdir ic8
ln -s "$seed/$branch/ics/level_008"/ic_* "$src/ic8"/ic_pvar_* ic8/
if [[ $branch == q ]];then
    cmp effective.nml <(sed 's/^ use_mond=.false.$/ use_mond=.true./' "$src/effective.nml")
else
    cmp effective.nml <(sed 's/^ nstepmax=64$/ nstepmax=2/;s/^ aout=.*/ aout=1.1/;s/^ aexp_step_limit=.*/ aexp_step_limit=0.00625/;/^ match_aout=/d' "$src/effective.nml")
fi
echo "$out/effective.nml branch=$branch, z99 two steps. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No dumps. Budget=1GiB free=$free" > output_policy.txt
git -C "$repo" archive "$rev" provenance/tools/{peak_limit_check,peak_parent_lstep,lcdm_g434_metal_pair,peak_qfixed_check,g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
sha256sum job.sbatch revision.txt executable_revisions.txt ramses_final3d effective.nml output_policy.txt provenance/tools/*.py tests/*.py ic8/ic_* ssp/* "$seed/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
if [[ $branch == q ]];then
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
else
    export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1
fi
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' "$f"; then exit 1; fi
done
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
test -z "$(find . -maxdepth 1 -type d -name 'output_*' -print -quit)"
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$out/tests:$out/provenance/tools"
py=/home/kjhan/miniconda3/bin/python
if [[ $branch == q ]];then
    grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
    awk '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!="T" || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
    "$py" -sB provenance/tools/peak_qfixed_check.py > summary.json
else
    "$py" -sB provenance/tools/peak_parent_lstep.py > summary.json
    "$py" -IsB provenance/tools/peak_limit_check.py 2 --startup > limit.json
fi
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 1073741824
sha256sum inputs.sha256 job.sbatch revision.txt effective.nml executable_revisions.txt output_policy.txt *.json timing.txt rank_*.log > artifacts.sha256
echo "REFERENCE_GATE_VERIFIED $branch" > COMPLETE
