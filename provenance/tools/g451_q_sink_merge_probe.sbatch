#!/bin/bash
#SBATCH --job-name=rar-g451-q-merge-probe
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_sink_merge_probe_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_sink_merge_probe_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
fixture=$base/runs/qumond_mpi_stellar_1763394
inputs=$fixture/ranks_1
production=$base/runs/g451_first_q_1914869
py=/home/kjhan/miniconda3/bin/python
rev=$1
root=$2
[[ $# == 2 && $rev =~ ^[a-f0-9]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_q_sink_merge_probe.sbatch")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"

if [[ $root == stage ]]; then
    root=$(mktemp -d "$base/runs/g451_q_sink_merge_probe_XXXXXXXX")
    cd "$root"
    printf '%s\n' "$rev" >revision.txt
    (
        cd "$fixture"
        grep -Fxq RAR_QUMOND_MPI_SINK_VERIFIED COMPLETE
        sha256sum --strict --status -c parents.sha256
        awk '$2=="ranks_1/run/ic_sink" || $2=="ranks_1/run/effective.nml"' artifacts.sha256 |
            sha256sum --strict --status -c -
    )
    (
        cd "$production"
        awk '$2=="ramses_final3d" || $2=="runtime.sh"' inputs.sha256 | sha256sum --strict --status -c -
    )
    (cd "$base/runs/qumond_seed_1753181"; sha256sum --strict --status -c inputs.sha256)
    (cd "$base/runs/qumond_cosmo_stellar_1751171"; sha256sum --strict --status -c inputs.sha256)
    for file in ic3 ic4 ic5 ssp; do ln -s "$inputs/$file" "$file"; done
    mkdir separated close
    for arm in separated close; do
        sed -E 's/^ nstepmax=8$/ nstepmax=1/; /^ smbh=\.true\./a\ rmerge=1.\n vrel_merge=.true.' \
            "$inputs/run/effective.nml" >"$arm/effective.nml"
        for config in 'nstepmax=1' 'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' \
            'fbackup=1000000000' 'cosmo=.true.' 'hydro=.true.' 'use_mond=.true.' \
            'sink_AGN=.true.' 'smbh=.true.' 'create_sinks=.false.' 'rmerge=1.' 'vrel_merge=.true.'; do
            grep -Fxq " $config" "$arm/effective.nml"
        done
    done
    cp "$inputs/run/ic_sink" separated/ic_sink
    "$py" -sB - <<'PY'
from pathlib import Path

original = Path("separated/ic_sink").read_text().splitlines()
rows = [line.split() for line in original]
if len(rows) != 2 or any(len(row) != 12 for row in rows):
    raise ValueError("Expected a two-body G451 merger fixture")
first, second = rows
if not 0 < float(first[0]) < float(second[0]):
    raise ValueError("Expected the second black hole to be the more massive member")
second[1] = str(float(first[1]) + 0.015625)
second[2:4] = first[2:4]
second[4] = str(float(first[4]) + 0.0001)
second[5:7] = first[5:7]
Path("close/ic_sink").write_text(original[0] + "\n" + " ".join(second) + "\n")
PY
    sha256sum "$production"/{ramses_final3d,runtime.sh} "$fixture"/{artifacts.sha256,parents.sha256} \
        "$base/runs/qumond_seed_1753181/inputs.sha256" "$base/runs/qumond_cosmo_stellar_1751171/inputs.sha256" \
        "$inputs/run"/{effective.nml,ic_sink} >parents.sha256
    {
        echo "One CPU and 2 GiB per independent case."
        echo "The separated control and close pair each take one step with the existing G451 executable."
        echo "Each deck requests one unreachable a=1.1 output. Expected snapshots and backups are zero."
        echo "Maximum diagnostics budget 256 MiB. Available bytes $(df -B1 --output=avail "$base" | tail -1)."
        realpath separated/effective.nml close/effective.nml
    } >output_policy.txt
    sha256sum revision.txt parents.sha256 output_policy.txt {separated,close}/{effective.nml,ic_sink} >stage.sha256
    cat output_policy.txt
    printf 'MERGE_PROBE_ROOT=%s\n' "$root"
    exit 0
fi

[[ $root == "$base"/runs/g451_q_sink_merge_probe_???????? && $SLURM_NTASKS == 2 && $SLURM_CPUS_PER_TASK == 1 ]]
cd "$root"
test "$root" = "$(pwd -P)"
mkdir claimed
echo "$SLURM_JOB_ID" >claimed/job
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cmp revision.txt <(printf '%s\n' "$rev")
sha256sum --strict --status -c stage.sha256 parents.sha256
cp "$0" job.sbatch
cat output_policy.txt
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 268435456
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_FFT_PRECOND=1
export RAR_QUMOND_EVOLVE_DT=0.00025 RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.125
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
env | sort | grep -E '^(RAR_|PHASE0_|I_MPI_)' >runtime.txt
marker='Composite sink evolution requires an unchanged catalogue at merger search'
workers=()
for arm in separated close; do
    (
        cd "$arm"
        status=0
        srun --exact --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores --kill-on-bad-exit=1 \
            --output=rank_0.log --error=rank_0.log "$production/ramses_final3d" effective.nml \
            </dev/null >launcher.log 2>&1 || status=$?
        printf '%s\n' "$status" >step-exit.txt
        awk '$1=="RAR_NATIVE_SINK_MODEL_V1" && $2==2 {seen=1} END {exit !seen}' rank_0.log
        if [[ $arm == separated ]]; then
            test "$status" -eq 0
            grep -Fq 'Run completed' rank_0.log
            if grep -Fq "$marker" rank_0.log; then exit 1; fi
        else
            test "$status" -ne 0
            grep -Fq "$marker" rank_0.log
        fi
        test -z "$(find . -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
    ) &
    workers+=("$!")
done
failed=0
for worker in "${workers[@]}"; do
    if ! wait "$worker"; then failed=1; fi
done
test "$failed" -eq 0
test "$(du -sb . | cut -f1)" -lt 268435456
sha256sum --strict --status -c stage.sha256 parents.sha256
sha256sum stage.sha256 claimed/job job.sbatch runtime.txt {separated,close}/{rank_0.log,launcher.log,step-exit.txt} \
    >artifacts.sha256
echo G451_QUMOND_SINK_MERGE_GUARD_VERIFIED >COMPLETE
