#!/bin/bash
#SBATCH --job-name=rar-g434-lcdm-full-pre
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_fullphysics_preflight_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_fullphysics_preflight_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass full committed revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/lcdm_g434_fullphysics_preflight.sbatch")
donor=$base/runs/lcdm_g434_twelve_from_1752802
standard=$base/runs/lcdm_g434_hllc_1762380
qumond=$base/runs/qumond_g434_sources_1765622
mode=${2:-baseline}
case "$mode" in
    baseline)
        build=$base/builds/qumond_g434_fft_1764118
        (cd "$build"; grep -Fxq G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
        digest=e2aaca51c3b2d275f1e99617ce53e96099bf045060550e9f5946583a504b8286
        ;;
    append)
        [[ ${3:?build job} =~ ^[0-9]+$ && ${4:?small validation job} =~ ^[0-9]+$ ]]
        build=$base/builds/g434_sink_popiii_$3
        small=$base/runs/g434_sink_tree_summary_small_$4
        (cd "$build"; grep -Fxq SINK_POPIII_BUILD_AND_UNIT_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256)
        (cd "$small"; grep -Fxq SINK_TREE_AGGREGATE_SMALL_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
        cmp "$build/revision.txt" "$small/executable_revision.txt"
        digest=$(awk '$2=="ramses_final3d"{print $1}' "$build/artifacts.sha256")
        grep -Fxq "$digest  $build/ramses_final3d" "$small/inputs.sha256"
        ;;
    *) exit 2;;
esac
(cd "$standard/full"; echo 'c93e2b3dfb3cb9a9446edcc2afbb3ceef6a7bf64439eadb7527ba60377b15249  effective.nml' | sha256sum --strict --status -c)
(cd "$qumond"; echo '93b65c02b3b8e6aa9d72a5c03e11360cdc208b192066b55eeb101cf34a5028c9  effective.nml' | sha256sum --strict --status -c)
(cd "$donor/zoom"; echo '1f5c20e2b12b63a8e786dfc39b476774e948231435401db7dab53a9b5c397c3b  matched.sha256' | sha256sum --strict --status -c
 grep -E '  (ic[0-9]+/|../ssp/)' matched.sha256 | sha256sum --strict --status -c -)
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 4294967296
out=$base/runs/lcdm_g434_fullphysics_preflight_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
cp "$build/ramses_final3d" .
printf '%s  ramses_final3d\n' "$digest" | sha256sum --strict --status -c
cat "$build/revision.txt" > executable_revision.txt
printf '%s\n' "$mode" > tree_mode.txt
if [[ $mode == append ]]; then
    printf '%s\n' "$small" > small_path.txt
    git -C "$repo" show "$revision:provenance/tools/g434_sink_tree_summary.py" > analyze_tree.py
fi
for l in 8 9 10 11 12; do ln -s "$donor/zoom/ic$l" "ic$l"; done
ln -s "$donor/ssp" ssp
# Original deck paths refer to ../ssp from a subdirectory. The run is in out.
cp "$standard/full/effective.nml" lcdm_input.nml
cp "$qumond/effective.nml" qumond_input.nml
sed -i 's@../ssp/@ssp/@g' lcdm_input.nml
git -C "$repo" show "$revision:provenance/tools/lcdm_g434_fullphysics_preflight.py" > make_deck.py
/home/kjhan/miniconda3/bin/python -sB make_deck.py lcdm_input.nml qumond_input.nml effective.nml
test ! -e ic_sink
for l in 8 9 10 11 12; do test ! -e "ic$l/ic_sink"; done
printf '%s\n' 'Purpose=Lambda CDM hydro reader and first-step test with QUMOND-matched stellar and AGN switches.' \
 "effective_namelist=$out/effective.nml" \
 'noutput=1 aout=1.1 (z=-0.0909091, unreachable), tout=1e100, foutput=1000000000, fbackup=1000000000.' \
 'nstepmax=1. No simulation snapshots or backups expected. Diagnostic storage budget 4 GiB.' \
 "free_bytes=$free. Grid and particle initial conditions are the original Group 434 LCDM zoom." \
 'Same stellar/AGN switches, HLLC, Courant 0.4, common-level step and no pressure fix as QUMOND. AMR criteria and cosmology remain different.' \
 "Sink append-rebuild mode=$mode. The append mode uses bounded per-rank aggregate records, with no particle dumps." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt executable_revision.txt tree_mode.txt make_deck.py ramses_final3d lcdm_input.nml qumond_input.nml effective.nml output_policy.txt > inputs.sha256
if [[ $mode == append ]]; then sha256sum small_path.txt analyze_tree.py "$small/artifacts.sha256" >> inputs.sha256; fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
if [[ $mode == append ]]; then
    export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
fi
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml </dev/null > run.log 2>&1
test -z "$(find . -maxdepth 1 \( -name 'output_[0-9]*' -o -name 'backup_[0-9]*' \) -print -quit)"
for marker in 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'Run completed'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'failed to converge|NaN/Inf detected|MPI_ABORT|ERROR:|FATAL:' run.log; then exit 1; fi
grep -Eq 'Main step=[[:space:]]*1 ' run.log
sha256sum --strict --status -c inputs.sha256
sha256sum run.log inputs.sha256 > artifacts.sha256
if [[ $mode == append ]]; then
    grep -Fq RAR_SINK_TREE_APPEND_REBUILD_V1 run.log
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B analyze_tree.py . --ranks 8 --expected-cdm 75559226 > tree_summary.json
    sha256sum tree_summary.json sink_tree_audit_rank*.txt >> artifacts.sha256
    printf '%s\n' LCDM_G434_FULLPHYSICS_APPEND_FIRSTSTEP_VERIFIED > COMPLETE
else
    printf '%s\n' LCDM_G434_FULLPHYSICS_FIRSTSTEP_VERIFIED > COMPLETE
fi
