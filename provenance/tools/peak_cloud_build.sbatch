#!/bin/bash
#SBATCH --job-name=rar-cloud-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_cloud_build.sbatch")
root=$base/builds/peak_cloud_build_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 8589934592
echo "Clean wide-key CPU build and fixed epoch tests. No IC, evolution, snapshots or backups. Budget 8 GiB, available bytes $free" > policy.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset PYTHONPATH PYTHONOPTIMIZE
for key in ${!RAR_@};do unset "$key";done
module -t list > modules.txt 2>&1
mpiifx --version > compiler.txt
mkdir source
git -C "$repo" archive "$rev" utils/scripts/cr_write_makefile.sh amr aton bin hydro pm poisson patch/{lagRamses,cuRamses} tests/{test_qumond_fixed_epoch.f90,test_rar_birth_mask.f90,test_rar_composite_birth.f90,run_rar_birth_mask.sh} provenance/tools/rar_uniform_cpu_build.sh provenance/results/peak_morton_1775060/probe.f90 | tar -xf - -C source
if compgen -G 'source/bin/*.o' || compgen -G 'source/bin/*.mod';then exit 1;fi
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90
source source/provenance/tools/rar_uniform_cpu_build.sh
args+=(NVAR=19 MORTON128=1 PHASE0_STELLAR_ENRICHMENT=1 GITHASH="$rev" GITBRANCH=codex/rar-qumond-amr-history GITREPO=git@github.com:kjhan0606/LagRamses.git)
case ${2:-default} in
    default) ;;
    cheb8) args+=(QUMOND_CHEB8=1) ;;
    *) exit 2 ;;
esac
printf '%s\n' "${args[@]}" > build_options.txt
sha256sum source/patch/lagRamses/{flag_utils.kjhan,qumond_composite_clouds,qumond_composite_particles,qumond_composite_sinks,qumond_composite_runtime}.f90 source/utils/scripts/cr_write_makefile.sh source/bin/Makefile source/patch/cuRamses/morton*.f90 source/patch/lagRamses/{qumond_native_partition,qumond_composite,restore_hdf5,amr_step.jaehyun}.f90 source/tests/test_qumond_fixed_epoch.f90 source/provenance/results/peak_morton_1775060/probe.f90 > inputs.sha256
env -u LD_LIBRARY_PATH bash source/tests/run_rar_birth_mask.sh > birth.log 2> birth.err
grep -q "Composite birth and two-tracer transport checks passed" birth.log
make -C source/bin -j1 "${args[@]}" ramses > make.log 2>&1
test -x "$exe"
for f in morton_keys morton_hash morton_init qumond_composite qumond_native_partition restore_hdf5 umuscl.kjhan;do
    grep -F -- " -o $f.o" make.log |grep -F -- '-DMORTON128'|grep -F -- '-DQUADHILBERT' >> commands.txt
done
if [[ ${2:-default} == cheb8 ]];then
    grep -F ' -o qumond_composite.o' commands.txt | grep -Fq -- '-DQUMOND_CHEB8'
else
    if grep -Fq -- '-DQUMOND_CHEB8' commands.txt;then exit 1;fi
fi
ldd "$exe" > libraries.txt
if grep -q 'not found' libraries.txt;then exit 1;fi
sed -e 's/only: amr_block_size/only: amr_block_size,qdp/' -e '/print .*, .BITS./a print *, "HILBERT_DIGITS",digits(1.0_qdp)\nif(digits(1.0_qdp)<75.or.MORTON_MAXBITS<23)error stop 9' source/provenance/results/peak_morton_1775060/probe.f90 > probe.f90
grep -q HILBERT_DIGITS probe.f90
ifx -qopenmp -I source/bin -check bounds probe.f90 source/bin/{amr_parameters.jaehyun,amr_commons.kjhan,morton_keys,morton_hash}.o -o probe
./probe > probe.txt
grep -Eq 'PASS +24 +1296' probe.txt
for k in 0 1;do
    RAR_QUMOND_FFT_PRECOND=$k make -C source/bin -j1 "${args[@]}" check_qumond_fixed_epoch > epoch$k.log 2>&1
    test "$(grep -c "PASS cloud parent protection" epoch$k.log)" = 4
    test "$(grep -c '^PASS three-level frozen publication' epoch$k.log)" = 2
    test "$(grep -c '^PASS fixed-epoch QUMOND interface regression' epoch$k.log)" = 2
    test "$(grep -c '^BASE_FFT_COMPARE' epoch$k.log)" = 8
done
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 epoch1.log
if grep -Fq RAR_QUMOND_FFT_PRECOND_V1 epoch0.log;then exit 1;fi
sha256sum --strict --status -c inputs.sha256
sha256sum source/bin/*.o source/bin/*.mod > objects.sha256
grep -q -- "-DNVAR=19" commands.txt
sha256sum birth.log birth.err job.sbatch revision.txt policy.txt build_options.txt compiler.txt modules.txt inputs.sha256 objects.sha256 make.log commands.txt libraries.txt probe.f90 probe.txt epoch*.log source/bin/{ramses_final3d,test_qumond_fixed_epoch} > artifacts.sha256
echo CLOUD_BUILD_VERIFIED > COMPLETE
