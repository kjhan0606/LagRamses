"""Build a measurement-only copy of the l_PP gravity runtime."""
from pathlib import Path
import hashlib

p = Path("qumond_composite_runtime.f90")
assert hashlib.sha256(p.read_bytes()).hexdigest()=="4a41c483b9a62a4975a101b497efdc15cd500a866b94a796f08035cb6bdb3103"
s = p.read_text()
new = Path("candidate.f90").read_text()
i = new.index("  subroutine prepare_regrid_guess()")
j = new.index("  end subroutine prepare_regrid_guess", i)+len("  end subroutine prepare_regrid_guess")
def insert(anchor, code):
    global s
    assert s.count(anchor)==1,anchor
    s = s.replace(anchor,code+"\n"+anchor)

insert("  real(dp),allocatable :: saved_gas(:)", """  real(dp),allocatable :: regrid_guess(:,:)
  integer(i8b) :: remap0,remap1""")
insert("  subroutine qumond_regrid_endpoint()",new[i:j])
insert("    call qumond_discard_cell_history()", """    call system_clock(remap0)
    call prepare_regrid_guess()
    call system_clock(remap1)
    if(.not.allocated(regrid_guess))call fail('comparison requires regrid guess')""")
insert("    logical,optional,intent(in)::regridded","    integer(i8b) :: cold_start")
insert("    call qumond_fixed_epoch_fields(mesh,density,pn,pq,have_q_guess,phantom, &",
       "    if(allocated(regrid_guess))call system_clock(cold_start)")
# Both solves and gradients see exactly the same post-remap density.
# Never feed the comparison fields back to the hydro or checkpoint.
anchor = "    if(ierr/=0)call fail('force reconstruction')"
assert s.count(anchor)==1
s = s.replace(anchor,anchor+"""
    if(allocated(regrid_guess))then
       block
         integer(i8b) :: t1,t2,rate
         integer :: it(2),rc
         real(dp),allocatable :: a(:),b(:),ph(:),g(:,:)
         real(dp) :: fp,acc,ext(3),res(2),bal,ref,err,local(3),elapsed(3)
         integer :: q
         call system_clock(t1,rate)
         if(.not.present(regridded))call fail('unexpected comparison')
         if(.not.regridded.or.have_q_guess.or.rate<=0)call fail('invalid comparison state')
         allocate(a(mesh%n),b(mesh%n),ph(mesh%n),g(3,mesh%n))
         a=regrid_guess(mesh%cell,1);b=regrid_guess(mesh%cell,2)
         deallocate(regrid_guess)
         call qumond_fixed_epoch_fields(mesh,density,a,b,.true.,ph,fp,acc,ext,it,res,bal,partition)
         call composite_slopes(mesh,b,g,rc,partition)
         call system_clock(t2)
         if(rc/=0.or.fp/=fourpi.or.acc/=a0.or.any(ext/=external))call fail('comparison changed equation')
         local=real([remap1-remap0,t1-cold_start,t2-t1],dp)/real(rate,dp)
         do q=1,3
            elapsed(q)=composite_global_extreme(partition,local(q),minimum=.false.)
         enddo
         ref=composite_global_sum(partition,sum(mesh%volume*sum(gradient**2,dim=1)))
         err=composite_global_sum(partition,sum(mesh%volume*sum((g-gradient)**2,dim=1)))
         if(.not.ieee_is_finite(err).or.ref<=0d0.or..not.ieee_is_finite(ref))call fail('invalid field norm')
         err=sqrt(err/ref)
         if(myid==1)write(*,'(A,5(1X,I0),9(1X,ES24.16E3))') &
              'RAR_QUMOND_REGRID_SHADOW_V1',nstep_coarse,iterations,it,residual,res,bal,err,elapsed
         if(err>1d-6.or.maxval(res)>1d-9.or.bal>1d-12)call fail('post-regrid force disagreement')
       end block
    endif""")
p.write_text(s)
