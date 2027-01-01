! Counter-based sampling for the serial CPU stellar birth sweep.
! Philox4x32-10, Salmon et al. (SC11), doi:10.1145/2063384.2063405.
! The words below are unsigned 32-bit quantities stored in nonnegative int64.
module rar_stellar_seed
  use iso_fortran_env, only: int64
  implicit none
  private
  public :: rar_cell_seed, philox4x32_10
  integer(int64), parameter :: mask32 = 4294967295_int64
contains
  pure subroutine product_words(a,b,hi,lo)
    integer(int64), intent(in) :: a,b
    integer(int64), intent(out) :: hi,lo
    integer(int64) :: low_product, carry
    ! Split one factor in half to keep both products below 2**48.
    low_product = iand(a,65535_int64)*b
    carry = shiftr(a,16)*b + shiftr(low_product,16)
    hi = shiftr(carry,16)
    lo = ior(shiftl(iand(carry,65535_int64),16),iand(low_product,65535_int64))
  end subroutine product_words

  pure function philox4x32_10(counter,key) result(words)
    integer(int64), intent(in) :: counter(4),key(2)
    integer(int64) :: words(4),roundkey(2),hi1,lo1,hi3,lo3
    integer(int64), parameter :: weyl(2)=[int(z'9E3779B9',int64),int(z'BB67AE85',int64)]
    integer :: round
    words=counter
    roundkey=key
    do round=1,10
       call product_words(words(1),int(z'D2511F53',int64),hi1,lo1)
       call product_words(words(3),int(z'CD9E8D57',int64),hi3,lo3)
       words=[ieor(ieor(hi3,words(2)),roundkey(1)),lo3,ieor(ieor(hi1,words(4)),roundkey(2)),lo1]
       roundkey=iand(roundkey+weyl,mask32)
    end do
  end function philox4x32_10

  pure function rar_cell_seed(cell,step,level) result(seed)
    integer(int64), intent(in) :: cell(3)
    integer, intent(in) :: step,level
    integer :: seed(4),i
    integer(int64) :: words(4),state
    ! Use the full fine step. The fixed stream tag RAR1 is shared by the two gravity models.
    words=philox4x32_10([cell,int(step,int64)],[int(level,int64),int(z'52415231',int64)])
    ! ranf reads the 48-bit fraction before advancing the state. Odd states
    ! give the midpoints of 2**47 equiprobable bins and exclude zero.
    state=ior(shiftl(words(1),16),shiftr(words(2),16))
    state=ibset(state,0)
    do i=1,4
       seed(i)=int(ibits(state,12*(i-1),12))
    end do
  end function rar_cell_seed
end module rar_stellar_seed
