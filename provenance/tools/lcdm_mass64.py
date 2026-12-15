"""Read-only mass and tree check for the one-rank 64/128 LCDM replay."""
from pathlib import Path

target = Path("source/patch/cuRamses/diag_eint.f90")
a = target.read_text()


def replace(marker,extra):
    global a
    if a.count(marker)!=1:
        raise ValueError(marker)
    a=a.replace(marker,extra)


replace("  logical,allocatable::seen(:)", """  logical,allocatable::seen(:)
  integer,allocatable :: seen_level(:)
  integer :: ncoarse,nfine,nfine_list
  real(dp) :: mcoarse,mfine
  real(16) :: wide_sum""")
replace("     allocate(seen(size(idp)));seen=.false.", """     allocate(seen(size(idp)));seen=.false.
     if(ncpu/=1.or.levelmin/=6.or.nlevelmax/=7)error stop 61
     allocate(seen_level(size(idp)));seen_level=0
     ncoarse=0;nfine=0;nfine_list=0;wide_sum=0.0_16
     mcoarse=(1d0-omega_b/omega_m)*0.5d0**18
     mfine=mcoarse/8d0""")
replace("           if(seen(part))then", """           if(lev==7)nfine_list=nfine_list+1
           if(seen(part))then
              if(lev/=7.or.seen_level(part)/=6)error stop 62
              seen_level(part)=7""")
replace("              seen(part)=.true.", """              seen(part)=.true.
              seen_level(part)=lev""")
replace("                 local(nvar+3)=local(nvar+3)+mp(part)", """                 local(nvar+3)=local(nvar+3)+mp(part)
                 wide_sum=wide_sum+real(mp(part),16)
                 if(abs(mp(part)-mcoarse)<1d-13*mcoarse)then
                    ncoarse=ncoarse+1
                 else if(abs(mp(part)-mfine)<1d-13*mfine)then
                    nfine=nfine+1
                 else
                    error stop 63
                 endif""")
replace("  if(allocated(seen))deallocate(seen)", """  if(allocated(seen_level))then
     if(ncoarse/=258048.or.nfine/=32768)error stop 64
     if(abs(real(wide_sum,dp)-(1d0-omega_b/omega_m))>1d-13)error stop 65
     if(label=='paired_begin'.and.nstep_coarse==0)then
        if(local(nvar+9)/=0d0)error stop 66
     else
        if(local(nvar+9)/=dble(nfine_list))error stop 67
     endif
     write(*,'(A,1X,A,5(1X,I0),2(1X,ES26.17E3))')'RAR_CDM_EXACT_V1',trim(label), &
          nstep_coarse,ncoarse,nfine,nfine_list,int(local(nvar+9)),real(wide_sum,dp),local(nvar+3)
     deallocate(seen_level)
  endif
  if(allocated(seen))deallocate(seen)""")
target.write_text(a)
