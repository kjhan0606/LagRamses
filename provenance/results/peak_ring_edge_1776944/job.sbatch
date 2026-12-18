#!/bin/bash
#SBATCH --job-name=rar-ring-edge
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_edge_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_edge_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ring_edge.sbatch")
build=$base/builds/peak_dual_birth_1776581
(cd "$build";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
out=$base/analysis/peak_ring_edge_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
trap 'touch FAILED' ERR
grep -Fxq QUMOND_CHEB8=1 "$build/build_options.txt"
git -C "$repo" show "$rev:provenance/results/peak_disc_edge_1775586/deep.f90" > deep.f90
git -C "$repo" show "$rev:provenance/tools/peak_ring_density.inc" > ring.inc
git -C "$repo" show "$rev:provenance/results/peak_ring_reference_1776186/reference.tsv" > reference.tsv
git -C "$repo" show "$rev:provenance/results/peak_ring_response_1776198/summary.json" > previous.json
for p in peak_disc_edge peak_ring_edge;do git -C "$repo" show "$rev:provenance/tools/$p.py" > "$p.py";done
sed -i -e 's/character(8)::arg/character(8)::arg,mesh,source/' -e '/read(arg,\*)nlevelmax/a\ call get_command_argument(2,mesh)\n call get_command_argument(3,source)' \
 -e "s/if(lev==nlevelmax-1/if(mesh=='edge'.and.lev==nlevelmax-1/" \
 -e "/if(m%level(i)<nlevelmax-1/i\    if(mesh=='wide'.and.m%level(i)/=nlevelmax)cycle" deep.f90
{ echo "    if(source=='ring')then";cat ring.inc;echo "    endif"; } > source.inc
sed -i '/rho(i)=mass\*product/r source.inc' deep.f90
grep -Fq "if(source=='ring')" deep.f90
echo 'Fixed epoch, z=0. No namelist, evolution, snapshots or backups. Budget 1 GiB.' > policy.txt
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
case ${2:-base} in
    base|tracebase) levels="19 20 21" ;;
    fine|trace)
        levels=22
        sed -i 's/cap=100000$/cap=600000/;s/nlevelmax>21)/nlevelmax>22)/' deep.f90
        grep -Fq 'cap=600000' deep.f90
        grep -Fq 'nlevelmax>22)' deep.f90 ;;
    *) exit 2 ;;
esac
echo "$levels" > levels.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_FFT_PRECOND=1
bin=$build/source/bin
if [[ ${2:-base} == trace* ]];then
    for obj in qumond_composite qumond_composite_runtime;do
        cp "$build/source/patch/lagRamses/$obj.f90" .
        read -ra cc < <(grep "^mpiifx .* -o $obj.o$" "$build/make.log")
        test "${cc[0]}" = mpiifx
        for i in "${!cc[@]}";do
            case "${cc[i]}" in
                -I../patch/lagRamses) cc[i]="-I$build/source/patch/lagRamses" ;;
                ../patch/lagRamses/*.f90) cc[i]="$obj.f90" ;;
            esac
        done
        if [[ $obj == qumond_composite ]];then
            sed -i '/beta=weighted_norm(r);relative_residual=beta\/bnorm/a\       write(*,*) "TRUE_RESIDUAL",iterations,relative_residual\n       flush(6)
            /iterations=iterations+1;k=j/a\          if(mod(iterations,20)==0)then\n             write(*,*) "KRYLOV_RESIDUAL",iterations,abs(g(j+1))/bnorm\n             flush(6)\n          endif' "$obj.f90"
            grep -q TRUE_RESIDUAL "$obj.f90"
        else
            sed -i 's/1d-9,1200,40,iterations(/1d-9,1200,160,iterations(/g' "$obj.f90"
            test "$(grep -c '1d-9,1200,160,' "$obj.f90")" = 2
        fi
        "${cc[@]}" -I"$bin"
        printf '%s ' "${cc[@]}" -I"$bin" >> compile.txt
        echo >> compile.txt
    done
fi
mpiifx -qopenmp -fpp -I"$bin" -I"$build/source/patch/lagRamses" -DMORTON128 -DQUADHILBERT -check bounds -O1 -c deep.f90
read -ra args < <(grep ' -o test_qumond_fixed_epoch ' "$build/epoch0.log")
for i in "${!args[@]}";do
 case "${args[i]}" in
 test_qumond_fixed_epoch.o) args[i]=deep.o;;
 test_qumond_fixed_epoch) args[i]=deep;;
 qumond_composite.o|qumond_composite_runtime.o) if [[ ${2:-base} != trace* ]];then args[i]="$bin/${args[i]}";fi ;;
 *.o) args[i]="$bin/${args[i]}";;
 esac
done
test "${args[0]}" = mpiifx
sha256sum *.f90 *.inc *.py previous.json reference.tsv "$build"/{objects.sha256,epoch0.log} > inputs.sha256
"${args[@]}"
if [[ ${2:-base} == trace* ]];then
    sha256sum compile.txt qumond_composite*.o deep >> inputs.sha256
fi
for mesh in wide edge;do
    for source in smooth ring;do
        d=${mesh}_${source}
        mkdir "$d"
        (cd "$d";for lev in $levels;do
           srun --mpi=pmi2 -n1 ../deep "$lev" "$mesh" "$source" > "$lev.log" 2>&1
           grep -Fq SOLVE "$lev.log"
           test -s plane"$lev".txt
        done)
    done
done
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_ring_edge.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum */plane*.txt > planes.sha256
sha256sum job.sbatch revision.txt policy.txt levels.txt deep.f90 inputs.sha256 */*.log planes.sha256 summary.json > artifacts.sha256
echo RING_EDGE_VERIFIED > COMPLETE
