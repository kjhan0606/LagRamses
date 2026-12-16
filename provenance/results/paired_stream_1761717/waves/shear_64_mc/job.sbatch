#!/bin/bash
#SBATCH --job-name=rar-wave-replay
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:30:00
#SBATCH --array=0-13%8
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_resume_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_resume_%A_%a.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_stream_resume.sbatch")
built=$base/builds/paired_stream_1761604
verify_exe(){
    (cd "$built"
     grep -Fxq STREAM_BUILD_READY COMPLETE
     grep -Fxq ed89b7612ca10a420b7b1642fb76b024784bac20 revision.txt
     echo '4b547b8445af23914a1a69887f387bcfc5887f4d8f539a3fb6480b0a95f30b64  inputs.sha256'|sha256sum --status -c
     echo 'f75712f2a4b88dee89d323a530de6d849ca961d104453ac26f2cb66f665d9b58  source/bin/ramses_final3d'|sha256sum --status -c
     sha256sum --status -c inputs.sha256
     grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90
     grep -Fq "error stop 'nonzero shear force'" source/patch/lagRamses/amr_step.jaehyun.f90
     grep -Fq 'e_trunc=beta_fix*d*max(div,3.0*hexp*dx)**2' source/patch/cuRamses/godunov_fine.kjhan.f90)
}
verify_exe
orig=$base/runs/paired_stream_planes_1761627
part=${SLURM_ARRAY_TASK_ID:?}
r=group$part
root=$base/runs/paired_stream_resume_${SLURM_ARRAY_JOB_ID:?}_$part
check(){
    (cd "$orig"
     echo 'c51b23a3ed14289501d61095f5870d50318ac3e68aee43e0e33de140a1ebb016  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 parents.sha256 fields.sha256 "$r/inputs.sha256"
     grep -Fxq RAR_STREAM_STAGED COMPLETE
     grep -Fxq "110b3b7b8ce43a5d6e5c3d0f7091a51a748f1532" revision.txt
     grep -Fq '1761628 ' "$r/allocation.txt"
     test -e "$r/FAILED"
     test ! -e "$r/COMPLETE"
     cmp "$r/ramses_final3d" "$built/source/bin/ramses_final3d")
    test "$(df -B1 --output=avail "$base"|tail -1)" -gt 4294967296
}
check
mkdir "$root"
cd "$root"
cp "$orig"/{cases.txt,stage.sha256} .

mkdir "$r"
trap 'touch "$r/FAILED"' ERR
cp "$0" "$r/job.sbatch"
echo "$rev" > "$r/revision.txt"
echo "$SLURM_ARRAY_JOB_ID $SLURM_JOB_ID" > "$r/allocation.txt"
git -C "$repo" archive "$rev" -- 'provenance/tools/paired*.py' 'provenance/tools/test_paired*.py' provenance/tools/{lcdm_parent_source,qumond_parent_spectra,lcdm_g434_music_replay,qumond_noise_replay}.py tests/qumond_cosmo_step.nml.in tests/check_qumond_cosmo_step.py |tar -C "$r" -xf -
tools=$root/$r/provenance/tools
cmp "$tools/paired_shock_ic.py" "$orig/provenance/tools/paired_shock_ic.py"
src=$base/runs/paired_growth_from_1757679/source
test "$(git -C "$src" rev-parse HEAD)" = 6dd3c97d8c6e8968511cfdc2de51c57814d5fd63
cp "$built/source/bin/ramses_final3d" "$r/"
exe=$root/$r/ramses_final3d
cmp "$exe" "$built/source/bin/ramses_final3d"
sha256sum "$r"/{revision.txt,job.sbatch,allocation.txt,ramses_final3d,provenance/tools/*.py,tests/*} stage.sha256 > "$r/inputs.sha256"
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
for key in ${!RAR_@};do unset "$key";done
export RAR_SLOPE_COUNTS=1 RAR_GLOBAL_INVENTORY=1 RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1

py=/home/kjhan/miniconda3/bin/python
export PYTHONPATH="$tools:$root/$r/tests:$src/provenance/tools:$src/tests"
if [[ $part == 0 ]];then
    (cd "$tools";unset LD_LIBRARY_PATH;"$py" -B -m unittest discover -v -p 'test_paired_*.py') > "$r/tests.log" 2>&1
fi
mapfile -t items < <(grep "^$part " cases.txt)
test "${#items[@]}" = 1
for steps in 2 240;do
    for item in "${items[@]}";do
        read -r slot name lev box kind beta <<< "$item"
        here=$root/$name/n$steps
        if [[ $steps = 240 ]];then grep -Fxq VERIFIED "$name/n2/COMPLETE";fi
        check
        sha256sum --status -c "$r/inputs.sha256"
        initial=$orig/$name/n$steps
        mkdir -p "$here/run"
        for l in "$lev" "$((lev+1))";do
            input=$orig/fields/${kind}_$((2**lev))_${box}/ic$l
            test "$(realpath -e "$initial/ic$l")" = "$input"
            ln -s "$input" "$here/ic$l"
        done
        cp "$initial/run/effective.nml" "$here/run/"
        cmp "$initial/run/effective.nml" "$here/run/effective.nml"
        test -z "$(find "$initial/run" \( -name '*.h5' -o -name 'output_*' -o -name 'backup_*' \) -print -quit)"
        if [[ $steps = 2 || $lev = 5 ]];then
            grep -Fq '1761628 ' "$initial/launch.txt"
            grep -Fq 'Run completed' "$initial/run/run.log"
            cp "$initial/launch.txt" "$here/"
            for f in run.log entropy.bin gas_base.bin;do
                cp "$initial/run/$f" "$here/run/"
                cmp "$initial/run/$f" "$here/run/$f"
            done
            sha256sum "$initial"/{launch.txt,run/*} > "$here/original.sha256"
        else
            test "$lev" = 6
            test -z "$(find "$initial/run" -mindepth 1 ! -name effective.nml -print -quit)"
            echo "$SLURM_ARRAY_JOB_ID $SLURM_JOB_ID $rev $here/run/effective.nml" |tee "$here/launch.txt"
            (cd "$here/run";srun --input=none --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml </dev/null > run.log 2>&1)
        fi
        log=$here/run/run.log
        grep -Fq 'Run completed' "$log"
        if grep -Eiq 'failed to converge|FATAL:|ERROR:|NaN/Inf detected|\*\*\* DIAG|nonpositive thermal' "$log";then false;fi
        (unset LD_LIBRARY_PATH;"$py" -B "$tools/paired_shock_admit.py" "$here" "$lev" "$box" "$kind" "$steps" 240) > "$here/audit.json"
        (cd "$here";sha256sum run/* launch.txt audit.json > artifacts.sha256
         if [[ $steps == 240 ]];then sha256sum transport.npz >> artifacts.sha256;fi
         sha256sum --status -c artifacts.sha256)
        if [[ -f "$here/original.sha256" ]];then sha256sum --status -c "$here/original.sha256";fi
        echo VERIFIED > "$here/COMPLETE"
    done
done
check
sha256sum --status -c "$r/inputs.sha256"
echo RAR_STREAM_GROUP_VERIFIED > "$r/COMPLETE"
