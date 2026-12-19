#!/bin/bash
#SBATCH --job-name=rar-wide-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_morton_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_morton_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_morton_build.sbatch")
root=$base/builds/peak_morton_$SLURM_JOB_ID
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
git -C "$repo" archive "$rev" utils/scripts/cr_write_makefile.sh amr aton bin hydro pm poisson patch/{lagRamses,cuRamses} tests/test_qumond_fixed_epoch.f90 provenance/tools/rar_uniform_cpu_build.sh provenance/results/peak_morton_1775060/probe.f90 | tar -xf - -C source
if compgen -G 'source/bin/*.o' || compgen -G 'source/bin/*.mod';then exit 1;fi
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90
source source/provenance/tools/rar_uniform_cpu_build.sh
args+=(MORTON128=1 PHASE0_STELLAR_ENRICHMENT=1 GITHASH="$rev" GITBRANCH=codex/rar-qumond-amr-history GITREPO=git@github.com:kjhan0606/LagRamses.git)
case ${2:-standard} in
    standard) ;;
    pop18|pop19|qmpi19|lmpi18)
        # Use the exact table from the legacy ΛCDM binary, only in this private build.
        table=$base/builds/g434_sink_popiii_1772756/patch/lagRamses/rar_popiii_data.inc
        echo "e8c8a899a64f96af25f8a7d624a754f16f805d1244a1615b9a7fd1e4915ec641  $table" | sha256sum --strict --status -c -
        cp "$table" source/patch/lagRamses/
        args+=(RAR_POPIII=1 "NVAR=${2: -2}")
        if [[ $2 == *19 ]];then args+=(QUMOND_CHEB8=1);fi
        if [[ $2 == lmpi18 ]];then args+=(RAR_POPIII_L_MPI=1);fi
        if [[ $2 == qmpi19 ]];then args+=(RAR_POPIII_Q_MPI=1);fi ;;
    *) exit 2 ;;
esac
printf '%s\n' "${args[@]}" > build_options.txt
sha256sum source/utils/scripts/cr_write_makefile.sh source/bin/Makefile source/patch/cuRamses/morton*.f90 source/patch/lagRamses/{qumond_native_partition,qumond_composite,restore_hdf5,amr_step.jaehyun}.f90 source/tests/test_qumond_fixed_epoch.f90 source/provenance/results/peak_morton_1775060/probe.f90 > inputs.sha256
sha256sum source/patch/cuRamses/{amr_commons.kjhan,update_time}.f90 >> inputs.sha256
if [[ ${2:-standard} != standard ]];then
    sha256sum source/patch/lagRamses/{stellar_ramses_runtime.f90,rar_popiii*.inc} >>inputs.sha256
    sha256sum source/patch/cuRamses/diag_eint.f90 source/patch/lagRamses/{stellar_source_increment,backup_hdf5}.f90 >>inputs.sha256
fi
make -C source/bin -j1 "${args[@]}" ramses > make.log 2>&1
test -x "$exe"
if [[ ${2:-standard} != standard ]];then
    grep ' -o stellar_ramses_runtime.o' make.log |grep -F -- '-DRAR_POPIII'|grep -F -- "-DNVAR=${2: -2} " >>commands.txt
    grep -aFq RAR_POPIII_V1 "$exe"
    if [[ $2 == lmpi18 ]];then
        grep -aFq RAR_LCDM_PRIMORDIAL_RESTART_TEST_V1 "$exe"
        sha256sum source/patch/lagRamses/amr_parameters.jaehyun.f90 >>inputs.sha256
    fi
    if [[ $2 == qmpi19 || $2 == lmpi18 ]];then grep -aFq RAR_POPIII_ID_V1 "$exe";fi
fi
for f in morton_keys morton_hash morton_init qumond_composite qumond_native_partition restore_hdf5 umuscl.kjhan;do
    grep -F -- " -o $f.o" make.log |grep -F -- '-DMORTON128'|grep -F -- '-DQUADHILBERT' >> commands.txt
done
ldd "$exe" > libraries.txt
if grep -q 'not found' libraries.txt;then exit 1;fi
sed -e 's/only: amr_block_size/only: amr_block_size,qdp/' -e '/print .*, .BITS./a print *, "HILBERT_DIGITS",digits(1.0_qdp)\nif(digits(1.0_qdp)<75.or.MORTON_MAXBITS<23)error stop 9' source/provenance/results/peak_morton_1775060/probe.f90 > probe.f90
grep -q HILBERT_DIGITS probe.f90
ifx -qopenmp -I source/bin -check bounds probe.f90 source/bin/{amr_parameters.jaehyun,amr_commons.kjhan,morton_keys,morton_hash}.o -o probe
./probe > probe.txt
grep -Eq 'PASS +24 +1296' probe.txt
for k in 0 1;do
    RAR_QUMOND_FFT_PRECOND=$k make -C source/bin -j1 "${args[@]}" check_qumond_fixed_epoch > epoch$k.log 2>&1
    test "$(grep -c '^PASS three-level frozen publication' epoch$k.log)" = 2
    test "$(grep -c '^PASS fixed-epoch QUMOND interface regression' epoch$k.log)" = 2
    test "$(grep -c '^BASE_FFT_COMPARE' epoch$k.log)" = 8
done
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 epoch1.log
if grep -Fq RAR_QUMOND_FFT_PRECOND_V1 epoch0.log;then exit 1;fi
sha256sum --strict --status -c inputs.sha256
sha256sum source/bin/*.o source/bin/*.mod > objects.sha256
sha256sum job.sbatch revision.txt policy.txt build_options.txt compiler.txt modules.txt inputs.sha256 objects.sha256 make.log commands.txt libraries.txt probe.f90 probe.txt epoch*.log source/bin/{ramses_final3d,test_qumond_fixed_epoch} > artifacts.sha256
echo WIDE_BUILD_VERIFIED > COMPLETE
