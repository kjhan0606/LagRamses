#!/bin/bash
#SBATCH --job-name=rar-base-tree
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_peak_base_tree_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_peak_base_tree_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/lcdm_peak_base_tree.sbatch")
old=$base/runs/lcdm_peak_l13_gate_1772687
mode=${2:-original}
case "$mode" in
 original)
    build=$base/builds/g434_sink_popiii_1772756
    marker=SINK_POPIII_BUILD_AND_UNIT_VERIFIED
    expected=adaaf201 ;;
 merged)
    build=$base/builds/lcdm_merged_inventory_1772767
    marker=MERGED_INVENTORY_BUILD_VERIFIED
    expected=7d29fe97 ;;
 *) exit 2 ;;
esac
(cd "$build"; grep -Fxq "$marker" COMPLETE
 grep -Eq "^${expected}[0-9a-f]{32}$" revision.txt
 if [[ "$mode" == original ]]; then sha256sum --strict --status -c inputs.sha256; fi
 sha256sum --strict --status -c artifacts.sha256)
(cd "$old"; sha256sum --strict --status -c inputs.sha256)
(cd "$base/runs/lcdm_g434_twelve_from_1752802/zoom"
 echo '1f5c20e2b12b63a8e786dfc39b476774e948231435401db7dab53a9b5c397c3b  matched.sha256' | sha256sum --strict --status -c -
 grep '  ../ssp/' matched.sha256 | sha256sum --strict --status -c -)
budget=2147483648
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt "$budget"
root=$base/runs/lcdm_peak_base_tree_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$build/ramses_final3d" .
cp "$build/revision.txt" executable_revision.txt
cp "$old"/{effective.nml,matched.json} .
ln -s "$old"/{ic8,ic9,ic10,ic11,ic12,ic13,ssp} .
echo 'ac33313917113921b4acd9909b715da0947f5072757a9661f16d2b12ce490836  effective.nml' | sha256sum --strict --status -c -
for name in lcdm_peak_base_tree lcdm_peak_l13_gate lcdm_g434_trace_density lcdm_g434_metal_layout lcdm_g434_metal_pair g434_sink_tree_summary; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
py=/home/kjhan/miniconda3/bin/python3
echo "Base tree diagnostic $root/effective.nml nstepmax=1 noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No dumps. Budget $budget free $free." | tee output_policy.txt
sha256sum job.sbatch revision.txt executable_revision.txt ramses_final3d effective.nml matched.json *.py output_policy.txt "$old/inputs.sha256" > inputs.sha256
unset PYTHONOPTIMIZE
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
export RAR_BASE_TREE_AUDIT=1
if [[ "$mode" == merged ]]; then export RAR_MERGED_AGN_INVENTORY=1; fi
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml </dev/null > run.log 2>&1
test -z "$(find . -maxdepth 1 \( -name 'output_[0-9]*' -o -name 'backup_[0-9]*' \) -print -quit)"
for marker in 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'Run completed'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'failed to converge|NaN/Inf detected|MPI_ABORT|ERROR:|FATAL:' run.log; then exit 1; fi
grep -Eq 'Main step=[[:space:]]*1 ' run.log
grep -Fq RAR_SINK_TREE_APPEND_REBUILD_V1 run.log
mkdir base
for f in base_tree_audit_rank*.txt; do ln -s "../$f" "base/${f/base_tree/sink_tree}"; done
env -u LD_LIBRARY_PATH "$py" -B g434_sink_tree_summary.py . --ranks 8 --expected-cdm 49953121 > tree_summary.json
env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_base_tree.py "$mode" > base_summary.json
if [[ "$mode" == merged ]]; then
    total=$(env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_l13_gate.py audit)
    test "$total" = 49953121
else
    echo "Original inventory failed. Diagnostic only." > EXPECTED_FAILURE
    cp base_summary.json summary.json
fi
sha256sum --strict --status -c inputs.sha256
test "$(du -sb . | cut -f1)" -lt "$budget"
sha256sum inputs.sha256 base_summary.json summary.json tree_summary.json effective.nml output_policy.txt *_tree_audit_rank*.txt > artifacts.sha256
sha256sum run.log > log.sha256
echo "BASE_TREE_DIAGNOSTIC_$mode" > COMPLETE
