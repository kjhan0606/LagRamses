#!/bin/bash
#SBATCH --job-name=rar-g451-fft-check
#SBATCH --partition=normal
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:18:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_fft_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_fft_check_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_fft_check.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
root=$base/builds/g451_fft_check_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
free=$(df -B1 --output=avail . | tail -1)
test "$free" -gt 4294967296
echo "Isolated CPU build and frozen fields only. No hydrodynamic evolution, dumps or backups. 4 GiB budget. $free bytes free." >policy.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
for key in ${!RAR_@}; do unset "$key"; done
py(){ env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$@"; }
d=$base/builds/peak_morton_1793072
old=$base/runs/qumond_cosmo_step_1747147
gas=$base/runs/paired_wave_cooling_1762360_1
(cd "$d"
 grep -Fxq WIDE_BUILD_VERIFIED COMPLETE
 grep -Fxq 057190887c8c7136747de8c7921b309fee187268 revision.txt
 echo 'c17cac5ea29321c51799d132f23348ae055f09437dea171d479e34670dba9d8d  artifacts.sha256'|sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
cmp "$d/source/bin/ramses_final3d" "$base/runs/g451_extend_q_1804769/ramses_final3d"
(cd "$old"
 grep -Eq 'VERIFIED|COMPLETE' COMPLETE
 sha256sum --strict --status -c <<'SUM'
2be8525cc4c05a123bf5420e6151db4b619341f7549509cb93a98377cecafa66  qumond/composite_epoch_00002_leaf.tsv
5067b0f799e7a13ffe5c2f9ed403c40fffc2cfb5ef919c180913112c0a079f9a  qumond/composite_faces.tsv
SUM
)
(cd "$gas"; grep -Fxq RAR_COOLING_PAIR_VERIFIED COMPLETE;sha256sum --strict --status -c full/artifacts.sha256)
mkdir native dense sparse serial mpi
ln -s "$old/qumond/composite_epoch_00002_leaf.tsv" native/leaf.tsv
ln -s "$old/qumond/composite_faces.tsv" native/faces.tsv
ln -s "$gas/full/run/entropy.bin" native/entropy.bin
cp "$gas/full/audit.json" native/
grep -A2 'RAR_QUMOND_PUBLICATION_V1' "$gas/full/run/run.log" | tail -3 >native/publication.txt
test "$(wc -w <native/publication.txt)" = 11
for f in qumond_composite.f90 amr_index.h; do show "patch/lagRamses/$f" > "$f";done
for f in qumond_mpi_fixture.f90 qumond_mpi_stub.f90; do show "tests/$f" > "$f";done
for f in g451_fft_test.py qumond_mpi.py paired_composite.py; do show "provenance/tools/$f" > "$f";done
show amr/mpi_mod.f90 >mpi_mod.f90
cmp amr_index.h "$d/source/patch/lagRamses/amr_index.h"
cmp "$d/source/patch/lagRamses/qumond_composite.f90" <(git -C "$repo" show 057190887c8c7136747de8c7921b309fee187268:patch/lagRamses/qumond_composite.f90)
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$d/source/patch/lagRamses/amr_step.jaehyun.f90"
mpiifx --version >compiler.txt
cmp compiler.txt "$d/compiler.txt"
sha256sum job.sbatch revision.txt compiler.txt policy.txt amr_index.h *.f90 *.py native/* "$d"/{artifacts,objects}.sha256 >inputs.sha256
# Only the composite solver is recompiled in the G451 binary. The private type
# belongs to one linear solve and cannot change the calling code's data layout.
# The linker needs the Intel runtime search path for HDF5's dependencies.
/home/kjhan/miniconda3/bin/python -IsB - "$d" >commands.txt <<'PY'
from pathlib import Path
import sys,shlex,subprocess
d=Path(sys.argv[1])
b=d/'source/bin'
def command(log,target):
    line,=[t for t in (d/log).read_text().splitlines() if t.startswith("mpiifx ") and (" -o "+target+" ") in t+" "]
    return shlex.split(line)
def run(args):
    print(shlex.join(args),flush=True)
    subprocess.run(args,check=True)
obj="qumond_composite.o"
compile=command("make.log",obj)
assert "../patch/lagRamses/qumond_composite.f90" in compile and "-DQUMOND_CHEB8" in compile
run(["-I." if v=="-I../patch/lagRamses" else "qumond_composite.f90" if v.endswith("/qumond_composite.f90") else v for v in compile]+["-I"+str(b)])
for log,target in (("make.log","ramses_final3d"),("epoch0.log","test_qumond_fixed_epoch")):
    args=command(log,target)
    assert args.count(obj)==1
    run([str(b/v) if v.endswith(".o") and v!=obj else v for v in args])
PY
grep -aFq RAR_QUMOND_SPARSE_FFT_V1 ramses_final3d
ldd ramses_final3d >libraries.txt
if grep -Fq 'not found' libraries.txt; then exit 1; fi
for k in 0 1; do
    RAR_QUMOND_FFT_PRECOND=$k ./test_qumond_fixed_epoch >epoch$k.log 2>&1
    grep -q 'PASS fixed-epoch QUMOND interface regression' epoch$k.log
done
# Exercise both preprocessor paths in isolation from the production modules.
(cd serial
 ifx -fpp -DWITHOUTMPI -DNPRE=8 -DUSE_FFTW -O2 -I.. -I/home/kjhan/local/include -c ../qumond_mpi_stub.f90 ../qumond_composite.f90
 ifx -fpp -DWITHOUTMPI -O2 -I.. -c ../qumond_composite.f90)
(cd mpi
 mpiifx -fpp -DNPRE=8 -DUSE_FFTW -DQUMOND_CHEB8 -O2 -check bounds -traceback -I.. -I/home/kjhan/local/include \
    ../mpi_mod.f90 ../qumond_mpi_stub.f90 ../qumond_composite.f90 ../qumond_mpi_fixture.f90 \
    -L/home/kjhan/local/lib -lfftw3_mpi -lfftw3 -o freeze)
py g451_fft_test.py prepare >geometry.txt
sha256sum *.bin >geometry.sha256
export RAR_QUMOND_MPI_FFT=1
for sample in native:1 native:3 native:4 gas64:1 gas64:4; do
    tag=${sample%:*}
    nr=${sample#*:}
    for kind in dense sparse; do
        if [[ $kind == sparse && $nr == 1 ]];then continue;fi
        (cd "$kind"
         if [[ $kind == sparse ]];then export RAR_QUMOND_SPARSE_FFT=1;fi
         for f in ../"$tag.$nr."*.bin;do ln -s "$f" .;done
         srun --ntasks="$nr" --mpi=pmi2 --cpu-bind=cores --kill-on-bad-exit=1 ../mpi/freeze "$tag" timed-fft >"$tag.$nr.log")
    done
done
py g451_fft_test.py compare
sha256sum --strict --status -c inputs.sha256 geometry.sha256
sha256sum {dense,sparse}/*.out >raw.sha256
sha256sum compiler.txt job.sbatch revision.txt policy.txt commands.txt libraries.txt inputs.sha256 geometry.txt geometry.sha256 raw.sha256 \
    epoch*.log mpi/freeze test_qumond_fixed_epoch ramses_final3d fields.json {dense,sparse}/*.{log,metrics} >artifacts.sha256
echo G451_FFT_CHECK_VERIFIED >COMPLETE
