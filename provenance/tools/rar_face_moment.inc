  ! The CPU-only diagnostic projects all changes onto the END window. Keep
  ! advection of the measurement frame separate from the gas flux itself.
  subroutine rar_flux_start(cfg)
    use omp_lib, only: omp_get_max_threads
    implicit none
    real(dp),intent(in)::cfg(18)
    integer::i,k
    real(dp)::vol,rho,p(3)
    if(omp_get_max_threads()/=1)call fail('face diagnostic requires one thread per rank')
    if(flux_live.or..not.evolution_open)call fail('face diagnostic start order')
    flux_live=.true.
    flux_cfg=cfg
    flux_axis=cfg(8:10)/norm2(cfg(8:10))
    flux_origin=cfg(2:4)+(evolution_start+evolution_dt-cfg(1))*cfg(5:7)
    flux_terms=0d0
    associate(mesh=>qh_composite_mesh)
    do i=1,mesh%n
       k=mesh%cell(i)
       vol=mesh%volume(i)
       rho=uold(k,1)
       p=uold(k,2:4)-rho*cfg(5:7)
       call rar_flux_project(mesh%center(:,i),vol*p,1)
       call rar_flux_project(mesh%center(:,i),-vol*rho*saved_force(k,:),2)
    enddo
    end associate
  end subroutine rar_flux_start

  subroutine rar_flux_project(point,impulse,term)
    implicit none
    real(dp),intent(in)::point(3),impulse(3)
    integer,intent(in)::term
    real(dp)::x(3),z,r,v,d
    integer::j
    x=modulo(point-flux_origin+0.5d0*boxlen,boxlen)-0.5d0*boxlen
    z=dot_product(x,flux_axis)
    if(abs(z)>=flux_cfg(12))return
    x=x-z*flux_axis
    r=norm2(x)
    if(r<=flux_cfg(13)-flux_cfg(11).or.r>=flux_cfg(18)+flux_cfg(11))return
    v=dot_product(x,impulse)*(1d0-(z/flux_cfg(12))**2)**3
    do j=1,6
       d=(r-flux_cfg(12+j))/flux_cfg(11)
       if(abs(d)<1d0)flux_terms(term,j)=flux_terms(term,j)+v*(1d0-d**2)**3
    enddo
  end subroutine rar_flux_project

  ! Riemann fluxes already include dt/dx. At a fine/coarse interface
  ! the coarse neighbour receives the opposite impulse in the fine volume.
  subroutine rar_flux_face(point,delta,vol,coarse)
    implicit none
    real(dp),intent(in)::point(3),delta(4),vol
    logical,intent(in)::coarse
    integer::term
    if(.not.flux_live)return
    term=merge(5,3,coarse)
    call rar_flux_project(point,vol*delta(2:4),term)
    call rar_flux_project(point,-vol*delta(1)*flux_cfg(5:7),term+1)
  end subroutine rar_flux_face

  subroutine rar_flux_finish()
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none
    integer::j,info
    if(.not.flux_live.or..not.evolution_open)call fail('face diagnostic end order')
#ifndef WITHOUTMPI
    if(ncpu>1)then
       call MPI_Allreduce(MPI_IN_PLACE,flux_terms,size(flux_terms),MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
       if(info/=MPI_SUCCESS)call fail('face diagnostic reduction')
    endif
#endif
    if(.not.all(ieee_is_finite(flux_terms)))call fail('nonfinite projected impulse')
    if(myid==1)then
       do j=1,6
          write(*,'(A,2(1X,I0),8(1X,ES25.16E3))') 'RAR_FACE_MOMENT_V1',nstep_coarse,j, &
               t,evolution_dt,flux_terms(:,j)
       enddo
    endif
    flux_live=.false.
  end subroutine rar_flux_finish
