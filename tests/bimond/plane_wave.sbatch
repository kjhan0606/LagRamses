#!/bin/bash
#SBATCH --job-name=rar-bimond-wave
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_wave_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_wave_%j.err
set -eo pipefail
source /opt/ohpc/pub/intel/oneapi-2025.03/setvars.sh >/dev/null 2>&1
set -u
umask 077
ulimit -c 0

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/1273975
revision=$1
kind=${2:-static}
case "$kind" in
    static) run=bimond_wave ;;
    flow) run=bimond_flow ;;
    *) exit 2 ;;
esac
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:tests/bimond/plane_wave.sbatch")
test -f "$build/COMPLETE"
grep -Fxq 'commit b289ba6accac98ccd6910c1e418a93c9adbeddb4' "$build/source.txt"
test "$(sha256sum "$build/source.patch" | cut -d' ' -f1)" = d5e2b97ce35da247f2e26594bd6abc24ddb9ea90eae0ac66dc1319909154d3e8
IFS= read -r executable < "$build/executable_path.txt"
test "$(sha256sum "$executable" | cut -d' ' -f1)" = 6049485b1ba40c2a356f67085be582bf8fd98ddccc16642b1e9503195dac6ed2
free_bytes=$(df -B1 --output=avail "$base" | tail -1)
test "$free_bytes" -gt "$((5*1024**3))"
root=$base/runs/${run}_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
git -C "$repo" archive "$revision" tests/bimond | tar -xf -
cp "$0" job.sbatch
printf '%s\n' "$revision" > analysis_revision.txt
cp "$build/source.txt" "$build/source.patch" "$build/executable.sha256" .
cp "$executable" ramses_final3d
sha256sum --status -c executable.sha256
cp tests/bimond/source_template.nml template.nml
printf '%s  %s\n' cab8af45923afa4b7aa5a8798caec444bed389535f9a6d22113bcbef59ea2b83 template.nml | sha256sum --status -c

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 I_MPI_FABRICS=shm PYTHONDONTWRITEBYTECODE=1
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
unset PYTHONPATH
python=/home/kjhan/miniconda3/bin/python
checker=$root/tests/bimond/verify_bimond_two_sector.py
if [[ $kind == flow ]]; then
    checker=$root/tests/bimond/velocity_wave.py
    cases=(flow16)
    args=()
    level=4
    steps=2
    static=.false.
    cap=3000000
    printf 'purpose=collisionless BIMOND counterflow, periodic 16^3\nnoutput=1 aout=1.1 tout=1.0d100 foutput=1 fbackup=1000000000 nstepmax=2\nsnapshots=2 scale_factor=1 estimate_bytes_per_dump=1200000 cap_bytes_per_dump=3000000 cap_bytes_total=6000000\nfree_bytes=%s\n' "$free_bytes" > launch.txt
else
    cases=(equalwave64 wave64_low wave64_high)
    args=("$root" --plane-wave)
    level=6
    steps=1
    static=.true.
    cap=150000000
    printf 'purpose=static, noncosmological BIMOND force check\nmesh=periodic, fixed 64^3\nnoutput=1 aout=1.1 tout=1.0d100 foutput=1 fbackup=1000000000 nstepmax=1\nsnapshots=3 scale_factor=1 estimate_bytes_per_dump=75000000 cap_bytes_per_dump=150000000 cap_bytes_total=450000000\nfree_bytes=%s\n' "$free_bytes" > launch.txt
fi
if [[ $kind == flow ]]; then
    env -u LD_LIBRARY_PATH "$python" "$checker" prepare
else
    env -u LD_LIBRARY_PATH "$python" "$checker" prepare "${args[@]}" --template template.nml
fi
cat launch.txt
for name in "${cases[@]}"; do
    path=$root/$name/effective.nml
    printf '%s\n' "$path" >> effective_namelist_paths.txt
    for setting in 'cosmo=.false.' 'hydro=.false.' 'pic=.true.' 'poisson=.true.' "static=$static" \
        'use_fftw=.true.' 'use_bimond=.true.' 'bimond_twin_matter=.true.' 'bimond_output_fields=.true.' \
        "levelmin=$level" "levelmax=$level" "nstepmax=$steps" 'noutput=1' 'aout=1.1' 'tout=1.0d100' \
        'foutput=1' 'fbackup=1000000000' 'abort_on_mg_nonconvergence=.true.'; do
        grep -Fxq " $setting" "$path"
    done
    if [[ $kind == flow ]]; then grep -Fxq ' courant_factor=0.05' "$path"; fi
    sha256sum "$name/effective.nml" "$name/ic_part" >> inputs.sha256
done
cat effective_namelist_paths.txt
for name in "${cases[@]}"; do
    (cd "$name" && mpirun -np 1 "$root/ramses_final3d" effective.nml > run.log 2>&1)
    for marker in 'Run completed' 'FFT direct solve DONE' 'BIMOND IC check passed; tagged twin count='; do
        grep -Fq "$marker" "$name/run.log"
    done
    if grep -Eiq 'ERROR:|failed to converge|NaN/Inf detected|Aborting' "$name/run.log"; then
        touch FAILED
        exit 1
    fi
    test "$(find "$name" -maxdepth 1 -type d -name 'output_[0-9]*' | wc -l)" -eq "$steps"
    if [[ $kind == flow ]]; then grep -Eq 'BIMOND gravity Courant factor: +5.0000E-02' "$name/run.log"; fi
    for ((i=1;i<=steps;i++)); do
        printf -v id '%05d' "$i"
        test -f "$name/output_$id/COMPLETE"
        test "$(stat -c %s "$name/output_$id/data_$id.h5")" -le "$cap"
    done
    test -z "$(find "$name" -maxdepth 1 -type d -name 'backup_[0-9]*' -print -quit)"
done
sha256sum --status -c inputs.sha256
env -u LD_LIBRARY_PATH "$python" "$checker" assess "${args[@]}"
sha256sum summary.json launch.txt template.nml source.patch */run.log */output_*/data_*.h5 > results.sha256
if [[ $kind == flow ]]; then
    echo BIMOND_COUNTERFLOW_VERIFIED > COMPLETE
    exit 0
fi
printf 'BIMOND_PLANE_WAVE_VERIFIED\n' > COMPLETE
