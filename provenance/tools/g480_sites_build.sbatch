#!/bin/bash
#SBATCH --job-name=rar-g480-sites-b
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_sites_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_sites_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
source_rev=9caad93707e30ecb12ce3e29449a0a46832f3b20
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_sites_build.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 4294967296
root=$base/builds/g480_sites_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "Group 480 reader build only, no dumps or backups, free_bytes=$free" > storage.txt
printf 'source=%s\nrunner=%s\n' "$source_rev" "$rev" > revisions.txt
cp "$0" job.sbatch
mkdir source
git -C "$repo" archive "$source_rev" amr aton bin hydro io mhd pario patch pm poisson rhd rt turb utils/scripts | tar -x -C source
file=patch/lagRamses/init_part.f90
cp "source/$file" original.f90
git -C "$repo" show "$rev:provenance/tools/g434_phase.patch" > phase.patch
git -C "$repo" show "$rev:provenance/tools/g480_instrument.py" > instrument.py
git -C source apply ../phase.patch
/home/kjhan/miniconda3/bin/python -IB instrument.py
target=source/patch/cuRamses/update_time.f90
git -C "$repo" show "$rev:provenance/tools/g480_census.inc" > census.inc
git -C "$repo" show "$rev:provenance/tools/g480_deep_patch.py" > deep.py
/home/kjhan/miniconda3/bin/python -IB deep.py
diff -u original.f90 "source/$file" > applied.patch || test "$?" = 1
test "$(grep -Fc 'if(nstep_coarse .ne. nstep_coarse_old)then' "$target")" = 1
sed -i '/if(nstep_coarse .ne. nstep_coarse_old)then/a\     call rar_g480_census' "$target"
printf '\n' >> "$target"
cat census.inc >> "$target"
echo census=1 >> revisions.txt
mg=source/patch/lagRamses/multigrid_fine_commons.f90
cmp "$target" "$base/builds/g480_reader_1760805/$target"
cmp "$mg" "$base/builds/g480_reader_1760805/$mg"
test "$(grep -Fc '   end do main_iteration_loop' "$mg")" = 1
test "$(grep -Fc 'if(const==0.0D0)then' "$target")" = 1
sed -i '/^   end do main_iteration_loop/a\   if(myid==1)write(*,"(A,2I6,6ES26.16E3,3(1X,L1))") "G480_MG_STOP",ilevel,iter, &\n        epsilon,err,res_norm2,i_res_norm2,rho_tot,1d-20*rho_tot**2, &\n        err<epsilon,res_norm2<1d-20*rho_tot**2,iter>=max(1,maxiter_fine)' "$mg"
sed -i '/if(const==0.0D0)then/i\     if(myid==1)write(*,"(A,I8,4ES26.16E3)") "G480_ENERGY_REF",nstep_coarse,const,epot_tot_int,epot_tot,ekin_tot' "$target"
grep -A3 'G480_MG_STOP' "$mg" > trace.txt
grep 'G480_ENERGY_REF' "$target" >> trace.txt
git -C "$repo" show "$rev:provenance/tools/g480_id_patch.py" > identity.py
/home/kjhan/miniconda3/bin/python -IB identity.py
git -C "$repo" show "$rev:provenance/tools/g480_sites_patch.py" > sites.py
/home/kjhan/miniconda3/bin/python -IB sites.py
extra=(sites.py identity.py deep.py census.inc "$target" "$mg" trace.txt)
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/dev-utilities/2025.3.0 intel/mpi/2021.17 gnu13/13.2.0
module list > modules.txt 2>&1
export OMP_NUM_THREADS=1
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
git -C "$repo" show "$rev:provenance/results/g434_birth_1751202/build_options.txt" > build_options.txt
mapfile -t args < build_options.txt
make -C source/bin -j1 "${args[@]}" GITHASH="$source_rev" GITBRANCH=g480-reader GITREPO=LagRamses > make.log 2>&1
grep -F -- "-c ../$file" make.log | grep -F -- '-DUSE_FFTW' | grep -F -- '-DNPRE=8' > command.txt
cp source/bin/ramses_final3d .
if grep -Fxq census=1 revisions.txt; then grep -aFq G480_CENSUS ramses_final3d; fi
if grep -Fxq probe=1 revisions.txt; then grep -aFq G480_INITIAL_FORCE ramses_final3d; fi
for token in G480_SITE_KEYS G480_ID_TRACE G480_MG_STOP G480_ENERGY_REF G480_BINS G480_SITES RAR_G434_PHASE_V1 RAR_AMR_MAP; do grep -aFq "$token" ramses_final3d; done
ldd ramses_final3d > libraries.txt
if grep -Fq 'not found' libraries.txt; then touch FAILED; exit 1; fi
grep -F -- '-c ../patch/lagRamses/flag_utils.kjhan.f90' make.log >> command.txt
sha256sum ramses_final3d job.sbatch storage.txt revisions.txt phase.patch instrument.py applied.patch command.txt modules.txt build_options.txt libraries.txt make.log "source/$file" "${extra[@]}" > artifacts.sha256
sha256sum -c --status artifacts.sha256
grep -aFq G480_IC_TOP ramses_final3d
echo G480_SITES_BUILD_ONLY > COMPLETE
