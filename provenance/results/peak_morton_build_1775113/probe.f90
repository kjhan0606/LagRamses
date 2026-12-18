program probe
use morton_keys
use morton_hash
use amr_commons, only: xg,nx,ny,nz,ncoarse
use amr_parameters, only: amr_block_size,qdp
implicit none
integer :: lev,i,j,k,dir,axis,child,parity,checks
integer(8) :: n,vals(6),coord(3),test(3),decoded(3),parent(3)
type(mkey_t) :: key,near,pk
nx=1;ny=1;nz=1;ncoarse=1;amr_block_size=8
allocate(xg(8,3),mort_table(24))
print *, 'BITS',MORTON_MAXBITS
print *, "HILBERT_DIGITS",digits(1.0_qdp)
if(digits(1.0_qdp)<75.or.MORTON_MAXBITS<23)error stop 9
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
