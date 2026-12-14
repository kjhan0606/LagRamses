#!/bin/bash
#SBATCH --job-name=rar-bim-restart
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_rational_restart_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_rational_restart_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full analysis commit}
[[ ${2:?build job number} =~ ^[0-9]+$ ]]
build=$base/builds/bimond_rational_$2
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:tests/bimond/rational_restart.sbatch")
grep -Fxq BUILD_COMPLETE "$build/COMPLETE"
(cd "$build" && sha256sum -c --quiet payload.sha256)
binary_rev=$(git -C "$build/source" rev-parse HEAD)
grep -Fxq "commit $binary_rev" "$build/revision.txt"
git -C "$repo" diff --quiet "$binary_rev" "$rev" -- . ':(exclude)tests/bimond'
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/runs/bimond_rational_restart_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
git -C "$repo" archive "$rev" tests/bimond | tar -xf -
cp "$0" job.sbatch
printf 'analysis=%s\nbinary=%s\nbuild=%s\nfree_bytes=%s\n' "$rev" "$binary_rev" "$build" "$free" > launch.txt
sha256sum "$build/ramses_final3d" > executable.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
module list > modules.txt 2>&1
cmp modules.txt "$build/modules.txt"
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 I_MPI_FABRICS=shm
checker() {
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python3 -B \
        "$root/tests/bimond/verify_restart.py" "$1" "$root" --rational "${@:2}"
}
checker prepare --template tests/bimond/source_template.nml
cat launch.txt output_policy.json
run_case() (
    cd "$root/$1"
    restart=2
    input=output_00002/data_00002.h5
    if [[ $1 == full ]]; then restart=0; input=ic_part; fi
    echo "$PWD/effective.nml" | tee -a "$root/effective_namelist_paths.txt"
    for item in cosmo=.false. pic=.true. hydro=.false. static=.false. poisson=.true. \
        use_mond=.true. use_fftw=.true. use_bimond=.true. bimond_rational=.true. \
        bimond_output_fields=.true. bimond_twin_matter=.true. abort_on_mg_nonconvergence=.true. \
        nrestart=$restart nstepmax=4 levelmin=4 levelmax=4 noutput=1 aout=1.1 tout=1.0d100 \
        foutput=1 fbackup=1000000000 courant_factor=0.05; do
        grep -Fxq " $item" effective.nml
    done
    sha256sum effective.nml "$input" > inputs.sha256
    rc=0
    mpirun -np 1 "$build/ramses_final3d" effective.nml >run.log 2>&1 || rc=$?
    echo "$rc" > exit_status.txt
    sha256sum -c --quiet inputs.sha256
    test -z "$(find . -maxdepth 1 -name 'backup_*' -print -quit)"
    if grep -Eiq 'failed to converge|NaN/Inf detected|segmentation fault' run.log; then return 1; fi
    case "$1" in
        full|resume)
            test "$rc" -eq 0
            grep -Fq 'Run completed' run.log
            grep -Fq 'BIMOND positive EH: alpha=beta=1' run.log
            first=1; solves=4
            if [[ $1 == resume ]]; then
                first=2; solves=2
                grep -Fq BIMOND_RESTART_IDENTITY_PASS run.log
            fi
            if grep -Eq 'ERROR:|BIMOND phantom source' run.log; then return 1; fi
            awk -v min="$solves" '
                /BIMOND_RATIONAL_SOLVE/ {
                    sub(/^[.]/,"0.",$3)
                    if (NF!=4 || $2 !~ /^[0-9]+$/ || $2<1 || $2>500 ||
                        $3 !~ /^[0-9]+([.][0-9]*)?([Ee][+-]?[0-9]+)?$/ ||
                        $3+0>1e-9 || $4!="0") bad=1
                    count++
                } END {exit (bad || count<min)}' run.log
            last=4 ;;
        *)
            test "$rc" -ne 0
            error='BIMOND checkpoint model identity missing or mismatched'
            if [[ $1 == wrapped_tag ]]; then error='unsupported BIMOND particle tag in checkpoint'; fi
            grep -Fq "ERROR: $error" run.log
            if grep -Eq 'Run completed|BIMOND_RATIONAL_SOLVE' run.log; then return 1; fi
            first=2; last=2 ;;
    esac
    test "$(find . -maxdepth 1 -name 'output_*' | wc -l)" -eq "$((last-first+1))"
    for ((i=first;i<=last;i++)); do
        printf -v id '%05d' "$i"
        test -f "output_$id/COMPLETE"
        test "$(stat -c %s "output_$id/data_$id.h5")" -le 3000000
    done
)
run_case full
checker resume
for name in resume old_schema missing_identity wrong_a0 wrapped_tag; do run_case "$name"; done
checker assess
sha256sum -c --quiet executable.sha256
sha256sum job.sbatch *.json *.txt */effective.nml */run.log */exit_status.txt full/ic_part */output_*/data_*.h5 > results.sha256
echo RATIONAL_RESTART_VERIFIED > COMPLETE
