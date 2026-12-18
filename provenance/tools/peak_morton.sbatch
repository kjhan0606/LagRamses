#!/bin/bash
#SBATCH --job-name=rar-morton
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_morton_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_morton_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_morton.sbatch")
out=$base/analysis/peak_morton_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
src=$base/builds/paired_fft_1760792/source/bin
grep -E '/(amr_parameters.jaehyun|amr_commons.kjhan|morton_keys|morton_hash)\.o$' "$base/builds/qumond_g434_fft_1764118/reference_objects.sha256" > objects.sha256
test "$(wc -l < objects.sha256)" -eq 4
sha256sum --strict -c objects.sha256
for f in morton_keys morton_hash;do git -C "$repo" show "$rev:patch/cuRamses/$f.f90" > "$f.f90";done
git -C "$repo" show "$rev:patch/lagRamses/amr_index.h" > amr_index.h
cat > probe.f90 <<'F90'
program probe
use morton_keys
use morton_hash
use amr_commons, only: xg,nx,ny,nz,ncoarse
use amr_parameters, only: amr_block_size
implicit none
integer :: lev,i,j,k,dir,axis,child,parity,checks
integer(8) :: n,vals(6),coord(3),test(3),decoded(3),parent(3)
type(mkey_t) :: key,near,pk
nx=1;ny=1;nz=1;ncoarse=1;amr_block_size=8
allocate(xg(8,3),mort_table(24))
print *, 'BITS',MORTON_MAXBITS
do lev=20,24
   n=2_8**(lev-1)
   if(n>2_8**MORTON_MAXBITS)then
      print *, 'OUT_OF_RANGE',lev
      cycle
   endif
   vals=[0_8,1_8,n/2-1,n/2,n-2,n-1]
   checks=0
   call morton_hash_init(mort_table(lev),64)
   call morton_hash_init(mort_table(lev-1),64)
   do i=1,6
   do j=1,6
   do k=1,6
      coord=[vals(i),vals(j),vals(k)]
      xg(1,:)=(real(coord,dp)+0.5_dp)/real(n,dp)
      key=grid_to_morton(1,lev)
      call morton_decode(key,decoded(1),decoded(2),decoded(3))
      if(any(decoded/=coord))error stop 1
      do dir=1,6
         axis=(dir+1)/2
         test=coord
         test(axis)=modulo(test(axis)+merge(1,-1,mod(dir,2)==0),n)
         near=morton_neighbor(key,dir,n,n,n)
         call morton_decode(near,decoded(1),decoded(2),decoded(3))
         if(any(decoded/=test))error stop 2
         parent=test/2
         pk=morton_encode(parent(1),parent(2),parent(3))
         child=int(sum(mod(test,2_8)*[1_8,2_8,4_8]))
         if(morton_parent(near)/=pk.or.morton_child(pk,child)/=near)error stop 3
         call morton_hash_insert(mort_table(lev),near,2)
         call morton_hash_insert(mort_table(lev-1),pk,3)
         if(morton_nbor_grid(1,lev,dir)/=2)error stop 4
         if(morton_nbor_cell(1,lev,dir)/=ncoarse+3+child*amr_block_size)error stop 5
         call morton_hash_delete(mort_table(lev),near)
         call morton_hash_delete(mort_table(lev-1),pk)
         if(morton_nbor_grid(1,lev,dir)/=0)error stop 6
         checks=checks+1
      enddo
   enddo
   enddo
   enddo
   print *, 'PASS',lev,checks
   call morton_hash_destroy(mort_table(lev))
   call morton_hash_destroy(mort_table(lev-1))
enddo
end program
F90
ifx --version > compiler.txt
sha256sum *.f90 amr_index.h "$src"/{morton_hash,morton_keys,amr_parameters,amr_commons}.mod > inputs.sha256
for mode in current wide; do
    mkdir "$mode"
    (
    cd "$mode"
    cp "$src"/{amr_parameters,amr_commons}.mod .
    if [[ $mode == current ]];then
        cp "$src"/{morton_keys,morton_hash}.{mod,o} .
    else
        ifx -O1 -check bounds -fpp -DMORTON128 -I.. -c ../morton_keys.f90 ../morton_hash.f90
    fi
    ifx -O1 -check bounds ../probe.f90 morton_keys.o morton_hash.o "$src"/{amr_parameters.jaehyun,amr_commons.kjhan}.o -o probe
    ./probe > ../"$mode.txt"
    )
done
grep -Eq 'PASS +22 +1296' current.txt
grep -Eq 'PASS +24 +1296' wide.txt
sha256sum --strict --status -c inputs.sha256 objects.sha256
sha256sum job.sbatch revision.txt compiler.txt inputs.sha256 objects.sha256 probe.f90 current.txt wide.txt > artifacts.sha256
echo MORTON_TESTED > COMPLETE
