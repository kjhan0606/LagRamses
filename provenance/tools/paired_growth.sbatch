#!/bin/bash
#SBATCH --job-name=rar-pair-grow
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_growth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_growth_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_growth.sbatch")
series=${2:-original}
case "$series" in
  original) root=$base/runs/paired_growth_from_1757679
            stage=b4e5f563f9bb74eabd008736f10a7faf7066820392c5a4a7ad9a42dc9f163c81;;
  tighter) root=$base/runs/paired_growth_from_1757725
           stage=b1066f778dfa18f65d555455bb145812d78e5a99daa1f27a9aef2a75bb401bf3;;
  matched) root=$base/runs/paired_growth_from_1757779
           stage=7df4542552963f296ed69a065ef70b063418086e08ab5f7313d8a29249cd8ca7;;
  *) exit 2;;
esac
old=$base/runs/paired_z49_center_from_1757586
parent=$base/analysis/qumond_parent_spectra_1757442
cd "$root"
check() {
    echo "$stage  stage.sha256"|sha256sum --status -c
    sha256sum --status -c stage.sha256
    (cd "$parent";sha256sum --status -c "$root/paired_inputs.sha256")
}
check
(cd "$old";echo '77ffba0c0c4b51d9203a26262c5124e08706c63d5f146d5e66fcdbcfb6311f9d  inputs.sha256'|sha256sum --status -c
 sha256sum --status -c inputs.sha256 raw.sha256 stage.sha256 artifacts.sha256)
before=731ed125762372b84f920b85cc200aa8a2b57f7e
grep -Fxq "$before" "$old/revision.txt"
git -C "$repo" diff --quiet "$before" "$rev" -- . ':(exclude)provenance' ':(exclude)tests'
git -C "$repo" diff --quiet "$before" "$rev" -- provenance/tools/{paired_step_inventory.patch,rar_uniform_cpu_build.sh}
mapfile -t configs < <(tail -n +2 cases.txt)
for row in "${configs[@]}";do
    read -r name br n dt <<< "$row"
    ic=qumond
    if [[ $br == lcdm ]];then ic=lcdm;fi
    for lev in ic4 ic5;do
        test "$(realpath -e "$name/$lev")" = "$parent/paired/$ic/$lev"
    done
    test -z "$(find "$name/run" -mindepth 1 ! -name effective.nml -print -quit)"
done
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4563402752
mkdir execution
trap 'if [[ ! -f COMPLETE ]]; then touch REVIEW_REQUIRED;fi' EXIT
cp "$0" job.sbatch
echo "job=$SLURM_JOB_ID series=$series runner=$rev free_bytes=$free" > launch.txt
echo "$rev" > revision.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
if [[ $series != original ]];then
    prev=$base/runs/paired_growth_from_1757679
    (cd "$prev"
     echo '17289c127515833ca9bc7e9767c02a82b4142ede4302f96650d90ecaeeb82d30  inputs.sha256' |sha256sum --status -c
     sha256sum --status -c inputs.sha256 stage.sha256)
    git -C "$repo" diff --quiet 6dd3c97d "$rev" -- provenance/tools/paired_growth.patch
    grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$prev/source/patch/lagRamses/amr_step.jaehyun.f90"
    cp "$prev"/{build_options.txt,compiler.txt,modules.txt,regression.log,python.log,inputs.sha256} execution/
    cp "$prev/source/bin/ramses_final3d" execution/
    exe=$root/execution/ramses_final3d
    echo "2fbbf5c86980649a1f6b8e21b4b77024c83fc95d76dd2f881c1ef4d7570a1f8f  $exe"|sha256sum --status -c
    sha256sum stage.sha256 job.sbatch launch.txt revision.txt execution/* > inputs.sha256
else
    # Preserve timestamps of unchanged objects from the isolated parent build.
    cp -a "$old/source" source
    git -C source checkout -q --detach "$rev"
    test "$(git -C source diff --name-only HEAD)" = patch/lagRamses/amr_step.jaehyun.f90
    cmp source/patch/lagRamses/amr_step.jaehyun.f90 "$old/source/patch/lagRamses/amr_step.jaehyun.f90"
    git -C source apply "$root/source/provenance/tools/paired_growth.patch"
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
fi
for key in ${!RAR_@};do unset "$key";done
export RAR_GLOBAL_INVENTORY=1 RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
failed=0
mapfile -t configs < <(tail -n +2 cases.txt)
for row in "${configs[@]}";do
    read -r name br n dt <<< "$row"
    check
    if [[ $br != lcdm ]];then
        export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
        export RAR_QUMOND_EVOLVE_DT="$dt"
    else
        unset RAR_QUMOND_STAGE_HISTORY RAR_QUMOND_COMPOSITE_PUBLISH RAR_QUMOND_COMPOSITE_EVOLVE RAR_QUMOND_EVOLVE_DT
    fi
    log=$name/run/run.log
    status=0
    (cd "$name/run" && srun --input=none --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml </dev/null >run.log 2>&1) || status=$?
    test -z "$(find "$name/run" \( -name '*.h5' -o -name 'output_*' -o -name 'backup_*' \) -print -quit)"
    if [[ $status != 0 ]] || ! grep -Fq 'Run completed' "$log" || \
       grep -Eiq 'failed to converge|FATAL:|ERROR:|NaN/Inf detected|\*\*\* DIAG|nonpositive thermal' "$log" || \
       [[ $(stat -c%s "$name/run/gas_base.bin") != $(((n+1)*4105*8)) ]];then
        echo "$name REVIEW $status" >> status.txt
        failed=1
        continue
    fi
    if [[ $br == lcdm ]];then
        grep -Fq 'FFT direct solve DONE' "$log"
        for lev in 4 5;do cmp "$old/lcdm/run/paired_force_$lev.tsv" "$name/run/paired_force_$lev.tsv";done
    fi
    echo "$name DONE" >> status.txt
done
check
sha256sum --status -c inputs.sha256
shopt -s nullglob
sha256sum inputs.sha256 status.txt */run/{run.log,gas_base.bin} */run/paired_force_*.tsv > raw.sha256
test "$failed" = 0
echo GROWTH_RUNS_FINISHED_REQUIRES_ANALYSIS > COMPLETE
