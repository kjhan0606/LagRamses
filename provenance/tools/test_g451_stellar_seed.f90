! Philox4x32-10 known answers from DEShawResearch/random123 tests/kat_vectors.
program test_g451_stellar_seed
  use iso_fortran_env, only: int64
  use rar_stellar_seed
  implicit none
  integer(int64),parameter :: full=4294967295_int64
  integer(int64) :: coords(3),w(4),value
  integer :: seed(4),i
  call check([0_int64,0_int64,0_int64,0_int64],[0_int64,0_int64],&
       '6627e8d5 e169c58d bc57ac4c 9b00dbd8')
  call check([full,full,full,full],[full,full],'408f276d 41c83b0e a20bc7c6 6d5451fd')
  call check([int(z'243F6A88',int64),int(z'85A308D3',int64),int(z'13198A2E',int64),int(z'03707344',int64)],&
       [int(z'A4093822',int64),int(z'299F31D0',int64)],'d16cfe09 94fdcceb 5001e420 24126ea1')
  coords=[1048575_int64,257_int64,800000_int64]
  w=philox4x32_10([coords,6170_int64],[20_int64,int(z'52415231',int64)])
  seed=rar_cell_seed(coords,6170,20)
  value=0
  do i=4,1,-1
     value=value*4096_int64+int(seed(i),int64)
  end do
  if(value/=ibset(w(1)*65536_int64+w(2)/65536_int64,0))error stop 'wrong seed packing'
  if(any(seed<0).or.any(seed>4095).or.mod(seed(1),2)/=1)error stop 'invalid ranf state'
  if(all(seed==rar_cell_seed(coords,6170+4096,20)))error stop 'step repeated'
  if(all(seed==rar_cell_seed(coords,6170,21)))error stop 'level repeated'
  do i=1,3
     coords(i)=coords(i)-1
     if(all(seed==rar_cell_seed(coords,6170,20)))error stop 'neighbour repeated'
     coords(i)=coords(i)+1
  end do
  print '(A)','G451_PHILOX_KNOWN_ANSWERS_PASS'
contains
  subroutine check(c,k,line)
    integer(int64),intent(in)::c(4),k(2)
    character(*),intent(in)::line
    integer(int64)::expected(4)
    read(line,'(4(Z8,1X))') expected
    if(any(philox4x32_10(c,k)/=expected))error stop 'Philox4x32-10 known answer mismatch'
  end subroutine
end program
