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
  integer :: inv_n_coarse,inv_n_fine,inv_n_fine_list
  real(dp) :: inv_m_coarse,inv_m_fine
  integer :: stale_entries
  real(16) :: wide_sum""")
replace("     allocate(seen(size(idp)));seen=.false.", """     allocate(seen(size(idp)));seen=.false.
     if(ncpu/=1.or.levelmin/=6.or.nlevelmax/=7)error stop 61
     stale_entries=0
     allocate(seen_level(size(idp)));seen_level=0
     inv_n_coarse=0;inv_n_fine=0;inv_n_fine_list=0;wide_sum=0.0_16
     inv_m_coarse=(1d0-omega_b/omega_m)*0.5d0**18
     inv_m_fine=inv_m_coarse/8d0""")
replace("              local(nvar+10)=local(nvar+10)+1d0", """              ! A null tail in a retired fine list can follow a parent relink.
              ! All addresses in the active parent list and fresh lists must be valid.
              if(part/=0.or.lev/=7.or.label/='paired_begin'.or.nstep_coarse==0)error stop 69
              local(nvar+10)=local(nvar+10)+1d0""")
replace("           if(seen(part))then", """           if(lev==7)inv_n_fine_list=inv_n_fine_list+1
           if(seen(part))then
              ! The parent list is authoritative after merge. make_tree_fine
              ! can relink nextp before the old child pointers are cleared.
              if(lev/=7)error stop 62
              if(seen_level(part)/=6)then
                 if(label/='paired_begin'.or.nstep_coarse==0)error stop 68
                 stale_entries=stale_entries+1
              endif
              seen_level(part)=7""")
replace("              seen(part)=.true.", """              seen(part)=.true.
              seen_level(part)=lev""")
replace("                 local(nvar+3)=local(nvar+3)+mp(part)", """                 local(nvar+3)=local(nvar+3)+mp(part)
                 wide_sum=wide_sum+real(mp(part),16)
                 if(abs(mp(part)-inv_m_coarse)<1d-13*inv_m_coarse)then
                    inv_n_coarse=inv_n_coarse+1
                 else if(abs(mp(part)-inv_m_fine)<1d-13*inv_m_fine)then
                    inv_n_fine=inv_n_fine+1
                 else
                    error stop 63
                 endif""")
replace("  if(allocated(seen))deallocate(seen)", """  if(allocated(seen_level))then
     if(inv_n_coarse/=258048.or.inv_n_fine/=32768)error stop 64
     if(abs(real(wide_sum,dp)-(1d0-omega_b/omega_m))>1d-13)error stop 65
     if(label=='paired_begin'.and.nstep_coarse==0)then
        if(local(nvar+9)/=0d0)error stop 66
     else
        if(local(nvar+9)/=dble(inv_n_fine_list))error stop 67
     endif
     write(*,'(A,1X,A,7(1X,I0),2(1X,ES26.17E3))')'RAR_CDM_EXACT_V2',trim(label), &
          nstep_coarse,inv_n_coarse,inv_n_fine,inv_n_fine_list,int(local(nvar+9)),stale_entries, &
          int(local(nvar+10)),real(wide_sum,dp),local(nvar+3)
     deallocate(seen_level)
  endif
  if(allocated(seen))deallocate(seen)""")
target.write_text(a)
