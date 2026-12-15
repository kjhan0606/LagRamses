#!/bin/bash
#SBATCH --job-name=rar-thermal
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_thermal_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_thermal_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_thermal.sbatch")
root=$base/runs/lcdm_thermal_from_1757779
old=$base/runs/paired_growth_from_1757679
parent=$base/runs/paired_growth_from_1757725
cd "$root"
check() {
    echo 'b929d7ede28584984f85fe5b4ec7e6b2e3b3453ca612fdfb822f0641ef85b058  stage.sha256'|sha256sum --status -c
    sha256sum --status -c stage.sha256
    (cd "$old"
     echo '17289c127515833ca9bc7e9767c02a82b4142ede4302f96650d90ecaeeb82d30  inputs.sha256'|sha256sum --status -c
     sha256sum --status -c inputs.sha256)
    (cd "$parent"
     echo '83886c52b0b4dba18d6a639b974219a21cfc59f8fb0ef6c5ff935a5dd0d09932  raw.sha256'|sha256sum --status -c
     sha256sum --status -c raw.sha256)
    (cd "$base/analysis/qumond_parent_spectra_1757442";sha256sum --status -c "$root/paired_inputs.sha256")
}
check
git -C "$repo" diff --quiet 6dd3c97d "$rev" -- . ':(exclude)provenance' ':(exclude)tests'
for name in minmod flat;do
    for lev in ic4 ic5;do
        test "$(realpath -e "$name/$lev")" = "$(realpath -e "$parent/lcdm/$lev")"
    done
    test -z "$(find "$name/run" -mindepth 1 ! -name effective.nml -print -quit)"
done
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4563402752
mkdir execution
trap 'if [[ ! -f COMPLETE ]]; then touch REVIEW_REQUIRED;fi' EXIT
cp "$0" job.sbatch
echo "job=$SLURM_JOB_ID runner=$rev free_bytes=$free" > launch.txt
echo "$rev" > revision.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
# Preserve timestamps of unchanged objects from the isolated parent build.
cp -a "$old/source" source
git -C source checkout -q --detach "$rev"
test "$(git -C source diff --name-only HEAD)" = patch/lagRamses/amr_step.jaehyun.f90
cmp source/patch/lagRamses/amr_step.jaehyun.f90 "$old/source/patch/lagRamses/amr_step.jaehyun.f90"
git -C source apply "$root/source/provenance/tools/paired_thermal.patch"
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90
tools=$root/source/provenance/tools
source "$tools/rar_uniform_cpu_build.sh"
module -t list > modules.txt 2>&1
mpiifx --version > compiler.txt
cmp build_options.txt "$old/build_options.txt"
sha256sum source/bin/*.o > inherited.sha256
make -C source/bin -j1 "${args[@]}" > make.log 2>&1
grep -Fq ' -c ../patch/lagRamses/amr_step.jaehyun.f90' make.log
if cmp -s "$exe" "$old/source/bin/ramses_final3d";then exit 1;fi
make -C source/bin -j1 "${args[@]}" check_qumond_fixed_epoch > regression.log 2>&1
grep -Fq 'PASS weak contrast and direct compatibility guard' regression.log
(cd "$tools"; env -u LD_LIBRARY_PATH PYTHONPATH="$root/source/tests" "$python" -B -m unittest discover -v -p 'test_paired_*.py') > python.log 2>&1
sha256sum stage.sha256 job.sbatch launch.txt revision.txt modules.txt compiler.txt build_options.txt inherited.sha256 make.log regression.log python.log source/bin/ramses_final3d source/patch/lagRamses/{amr_step.jaehyun,qumond_composite_runtime}.f90 > inputs.sha256
for key in ${!RAR_@};do unset "$key";done
export RAR_GLOBAL_INVENTORY=1 RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
for name in flat minmod;do
    check
    log=$name/run/run.log
    rc=0
    (cd "$name/run" && srun --input=none --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml >run.log 2>&1) || rc=$?
    echo "$name $rc" >> status.txt
    test -z "$(find "$name/run" \( -name '*.h5' -o -name 'output_*' -o -name 'backup_*' \) -print -quit)"
    grep -Fq 'FFT direct solve DONE' "$log"
    for lev in 4 5;do cmp "$parent/lcdm/run/paired_force_$lev.tsv" "$name/run/paired_force_$lev.tsv";done
    if grep -Eiq 'failed to converge|NaN/Inf detected|NaN detected|FATAL:|^ *ERROR:' "$log";then exit 1;fi
    if [[ $name == flat ]];then
        test "$rc" = 0
        grep -q 'Run completed' "$log"
        if grep -Fq '*** DIAG' "$log";then exit 1;fi
    else
        test "$rc" = 128
        grep -Fq 'nonpositive thermal energy' "$log"
        cmp "$parent/lcdm/run/gas_base.bin" "$name/run/gas_base.bin"
    fi
done
sha256sum inputs.sha256 status.txt */run/{run.log,gas_base.bin,thermal.bin,paired_force_*.tsv} > raw.sha256
env -u LD_LIBRARY_PATH PYTHONPATH="$root/source/tests:$tools" "$python" -B "$tools/paired_thermal.py" > review.log 2> review.err
check
sha256sum --status -c raw.sha256 inputs.sha256
sha256sum raw.sha256 review.log review.err budget.json cell.csv > artifacts.sha256
echo THERMAL_FAILURE_REPRODUCED > COMPLETE
