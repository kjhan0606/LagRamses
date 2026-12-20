#!/bin/bash
#SBATCH --job-name=rar-g434-guess-b
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_guess_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_guess_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g434_guess_build.sbatch)
root=$base/builds/g434_guess_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
test "$(df -Pk .|awk 'NR==2{print $4}')" -gt 2097152
echo 'Build only, 2 GiB budget. Compare the original link and manufactured refinement fixture. No snapshots.' >policy.txt
probe=$base/builds/g434_expansion_1796094
link=$base/builds/qumond_g434_fft_1764118
old=$base/runs/rar_hilbert_restore_1763964
donor=$base/builds/paired_fft_1760792
mpi=$base/runs/qumond_mpi_stellar_1763434
cmp "$probe/artifacts.sha256" <(show provenance/results/g434_expansion_1796094/artifacts.sha256)
(cd "$probe";grep -Fxq G434_EXPANSION_FIXTURE_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$link";sha256sum --strict --status -c artifacts.sha256 reference_objects.sha256)
file=patch/lagRamses/qumond_composite_runtime.f90
mkdir -p patch/lagRamses
git -C "$repo" show "dc1f2173e99278085301d8cc63d55900778cd057:$file" >cold.f90
cmp cold.f90 "$old/$file"
git -C "$repo" show "59f6b7e1743bedb9288110440a1665d8b68f960a:$file" >donor.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
for key in ${!RAR_@}; do unset "$key"; done
mpiifx --version >compiler.txt
cmp compiler.txt "$probe/compiler.txt"
sha256sum revision.txt job.sbatch compiler.txt cold.f90 donor.f90 "$probe"/{artifacts.sha256,fixture.o} "$link"/{reference_objects.sha256,build.log} "$donor/make.log" >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB - "$link" "$probe" "$old" "$mpi" "$donor" "$file" >commands.log <<'PY'
from pathlib import Path
import sys, subprocess, shlex
link,probe,old,mpi,donor,file=map(Path,sys.argv[1:])
source=Path("cold.f90").read_text()
new=Path("donor.f90").read_text()
def extract(begin,end):
    assert new.count(begin)==1
    i=new.index(begin)
    return new[i:new.index(end,i)]
def insert(anchor,addition):
    global source
    assert source.count(anchor)==1
    source=source.replace(anchor,addition+anchor)
insert("  real(dp),allocatable :: saved_gas(:)","  real(dp),allocatable :: regrid_guess(:,:)\n")
insert("    call qumond_fixed_epoch_fields(mesh,density,pn,pq,have_q_guess,phantom, &",
       extract("    if(allocated(regrid_guess))then","    call qumond_fixed_epoch_fields("))
insert("  subroutine qumond_regrid_endpoint()",extract("  ! Initial vectors for a single solve","  subroutine qumond_regrid_endpoint()"))
start=source.index("    ! Cell addresses may be reused.")
end=source.index("    call qumond_discard_cell_history()",start)
source=source[:start]+extract("    ! Keep the optional Krylov seed separate","    call qumond_discard_cell_history()")+source[end:]
file.write_text(source)
def run(args):
    args=list(map(str,args))
    print(shlex.join(args),flush=True)
    subprocess.run(args,check=True)
obj="qumond_composite_runtime.o"
command,=[shlex.split(s) for s in (link/"build.log").read_text().splitlines()
          if s.startswith("mpiifx ") and " -o ramses_final3d " in s]
assert command.count(str(old/obj))==1 and command.count("qumond_composite.o")==1
command[command.index("qumond_composite.o")]=str(link/"qumond_composite.o")
command.extend(["expansion.o","work.o","patch.o","-Wl,--wrap=set_uold_","-Wl,--wrap=flag_fine_"])
for name in ("expansion.o","work.o","patch.o","fixture.o"):
    Path(name).symlink_to(probe/name)
run(command)
run(["cmp","ramses_final3d",probe/"ramses_final3d"])
run(["mv","ramses_final3d","reference"])
compile_args,=[shlex.split(s) for s in (donor/"make.log").read_text().splitlines()
               if s.startswith("mpiifx ") and s.endswith(" -o "+obj)]
compile_args[1:1]=["-I"+str(p) for p in (old,mpi,donor/"source/bin")]
compile_args[compile_args.index("../"+str(file))]=str(file)
compile_args[compile_args.index("-I../patch/lagRamses")]="-I"+str(donor/"source/patch/lagRamses")
run(compile_args)
command[command.index(str(old/obj))]=obj
run(command)
main,=[s for s in command if s.endswith("/ramses.o")]
command[command.index(main)]="fixture.o"
command[command.index("ramses_final3d")]="fixture"
run(command)
PY
diff -u cold.f90 "$file" >guess.patch || test "$?" = 1
test -s guess.patch
grep -aFq RAR_QUMOND_REGRID_GUESS_V1 ramses_final3d
./fixture >test.log
cmp test.log "$probe/test.log"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 policy.txt revision.txt job.sbatch commands.log compiler.txt reference "$file" guess.patch test.log ramses_final3d >artifacts.sha256
echo G434_GUESS_LINK_FIXTURE_VERIFIED >COMPLETE
