! Linked only into the isolated four-rank, one-thread replay. All inputs
! are read-only. No alternate temperature is passed back to the caller.
subroutine wind_cooling_replay(n,idx,den,temp,z,shield,dt,delta,unit_t,cellvol)
  use cooling_module, only: solve_cooling
  use amr_commons, only: myid,nstep_coarse
  use hydro_commons, only: uold
  implicit none
  integer,intent(in)::n,idx(n)
  real(8),intent(in)::den(n),temp(n),z(n),shield(n),dt,delta(n),unit_t,cellvol
  integer,parameter::max_targets=12,ntest=7
  real(8),save::knot(11),mixed(11),tracked(11)
  real(8)::solar
  integer,save::rank(max_targets),step(max_targets),cell(max_targets),count_rows=0
  real(8),save::rho(max_targets),met(max_targets),remove(max_targets),gas_mass(max_targets)
  integer::i,j,unit
  real(8)::d(ntest),t(ntest),b(ntest),zs(ntest),out(ntest),metal_without
  logical::failed

  if(count_rows==0)then
     open(newunit=unit,file='../targets.bin',action='read',status='old',access='stream',form='unformatted')
     read(unit)count_rows
     if(count_rows<1.or.count_rows>max_targets)error stop 'wind replay target count'
     do j=1,count_rows
        read(unit)rank(j),step(j),cell(j),rho(j),met(j),remove(j),gas_mass(j)
     enddo
     read(unit)knot,mixed,tracked
     close(unit)
  endif
  do j=1,count_rows
     if(rank(j)/=myid.or.step(j)/=nstep_coarse)cycle
     do i=1,n
        if(idx(i)/=cell(j))cycle
        write(*,'(A,3(1X,I0),4(1X,Z16.16))') 'RAR_WIND_INPUT_V1',myid,nstep_coarse,cell(j), &
             uold(idx(i),1),rho(j),uold(idx(i),6),met(j)
        ! Use exactly the conversion applied by the caller, including
        ! the precision of its default-real solar reference literal.
        solar=(uold(idx(i),6)/uold(idx(i),1))/z(i)
        metal_without=(uold(idx(i),6)-remove(j))/uold(idx(i),1)/solar
        if(metal_without<0.or.metal_without>=z(i))error stop 'wind residual range'
        d=den(i)
        b=shield(i)
        t=temp(i)
        ! As evolved, omit this increment's residual, no metal, solar.
        ! The extra three cases test hot gas at the same density and clock.
        zs=[z(i),metal_without,0d0,1d0,z(i),metal_without,1d0]
        t(5:7)=1d5
        call solve_cooling(d,t,zs,b,dt,out,ntest,failed)
        if(failed)error stop 'wind shadow solve failed'
        write(*,'(A,4(1X,I0),*(1X,ES26.17E3))') 'RAR_WIND_COOL_V1',myid,nstep_coarse,cell(j),j, &
             den(i),temp(i),shield(i),dt,z(i),metal_without,delta(i),unit_t,cellvol,gas_mass(j),out,solar
        ! Hypothetical 1 Myr mixtures at fixed gas mass and pre-step T/mu.
        ! Only the scalar cooling abundance is perturbed.
        block
          integer::l
          do l=1,11
             zs(1:3)=[knot(l),mixed(l),tracked(l)]/solar
             call solve_cooling(d,t,zs,b,dt,out,3,failed)
             if(failed)error stop 'wind mixture solve failed'
             write(*,'(A,2(1X,I0),*(1X,ES26.17E3))') 'RAR_WIND_MIX_V1',j,l,out(1:3)
          enddo
        end block
     enddo
  enddo
end subroutine wind_cooling_replay
