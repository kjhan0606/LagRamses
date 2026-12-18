#!/bin/bash
#SBATCH --job-name=rar-lcdm-l13-read
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_peak_l13_gate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_peak_l13_gate_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?committed revision}
ic=${2:?verified L13 LCDM initial conditions job}
[[ $ic =~ ^[0-9]+$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/lcdm_peak_l13_gate.sbatch")
seed=$base/initial_conditions/lcdm_peak_l13_ic_$ic
gate=$base/runs/lcdm_g434_fullphysics_preflight_1767663
build=$base/builds/lcdm_merged_inventory_1772767
(cd "$build"; grep -Fxq MERGED_INVENTORY_BUILD_VERIFIED COMPLETE
 grep -Fxq 7d29fe97eb4c3e470c1ec166582a4129fbab947d revision.txt
 sha256sum --strict --status -c artifacts.sha256
 echo '3f5f12d6c106e59f00040a0de168cb1a3ddf026f849f2afdc40a61765942e8a7  ramses_final3d' | sha256sum --strict --status -)
(cd "$seed"; grep -Fxq LCDM_PEAK_L13_PHASE_AND_MASK_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$gate"; grep -Fxq LCDM_G434_FULLPHYSICS_APPEND_FIRSTSTEP_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256
 grep -Fxq 14dd979a67368a23a7b1e731975aa41fe7baa732 executable_revision.txt
 echo '8b29cf38c2e54252a9c192dfb9c644b9e2fb27ba0d11bc478c6f10d40803e64d  effective.nml' | sha256sum --strict --status -c -)
donor=$base/runs/lcdm_g434_twelve_from_1752802
(cd "$donor/zoom"; echo '1f5c20e2b12b63a8e786dfc39b476774e948231435401db7dab53a9b5c397c3b  matched.sha256' | sha256sum --strict --status -c -
 grep '  ../ssp/' matched.sha256 | sha256sum --strict --status -c -)
free=$(df -B1 --output=avail "$base"|tail -1)
budget=8589934592
test "$free" -gt $((2*budget))
root=$base/runs/lcdm_peak_l13_gate_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$build/ramses_final3d" .
cp "$build/revision.txt" executable_revision.txt
cp "$gate/effective.nml" donor.nml
cp "$seed/matched.json" .
ln -s "$donor/ssp" ssp
for name in lcdm_peak_base_tree lcdm_peak_l13_gate lcdm_g434_trace_density lcdm_g434_metal_layout lcdm_g434_metal_pair g434_sink_tree_summary; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
py=/home/kjhan/miniconda3/bin/python3
"$py" -B lcdm_peak_l13_gate.py prepare "$seed"
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.true.' 'poisson=.true.' 'use_mond=.false.' 'use_fftw=.true.' \
 'nrestart=0' 'nstepmax=1' 'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' \
 'levelmin=8' 'levelmax=14' 'rar_birth_level=13' 'ivar_refine=18' 'nsubcycle=12*1' 'abort_on_mg_nonconvergence=.true.' \
 'sink=.true.' 'sink_AGN=.true.' 'agn=.true.' 'cooling=.true.' 'metal=.true.' 'eps_star=0.01' 'rt=.false.' 'dust_mass_enabled=.false.'; do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
printf '%s\n' 'One LCDM L13 reader and first hydro step, L14 allowed by adaptive birth contract, stellar channels, enrichment, AGN and cooling, no RT or dust.' \
 "Effective namelist=$root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9 nstepmax=1." \
 "Zero snapshots or backups. Primordial fields and logs budget=$budget bytes, free=$free." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt executable_revision.txt ramses_final3d donor.nml effective.nml output_policy.txt *.py matched.json selected_inputs.sha256 ic*/ic_* "$seed/artifacts.sha256" "$gate/artifacts.sha256" "$build/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
unset PYTHONOPTIMIZE
export RAR_BASE_TREE_AUDIT=1 RAR_MERGED_AGN_INVENTORY=1
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml </dev/null > run.log 2>&1
test -z "$(find . -maxdepth 1 \( -name 'output_[0-9]*' -o -name 'backup_[0-9]*' \) -print -quit)"
for marker in 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'Run completed'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'failed to converge|NaN/Inf detected|MPI_ABORT|ERROR:|FATAL:' run.log; then exit 1; fi
grep -Eq 'Main step=[[:space:]]*1 ' run.log
grep -Fq RAR_SINK_TREE_APPEND_REBUILD_V1 run.log
total=$(env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_l13_gate.py audit)
env -u LD_LIBRARY_PATH "$py" -B g434_sink_tree_summary.py . --ranks 8 --expected-cdm "$total" > tree_summary.json
mkdir base
for f in base_tree_audit_rank*.txt; do ln -s "../$f" "base/${f/base_tree/sink_tree}"; done
env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_base_tree.py merged > base_summary.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb . | cut -f1)" -lt "$budget"
sha256sum run.log inputs.sha256 summary.json tree_summary.json base_summary.json *_tree_audit_rank*.txt > artifacts.sha256
echo LCDM_PEAK_L13_FIRSTSTEP_VERIFIED > COMPLETE
