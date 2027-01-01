! Bare BIMOND, common flat FLRW, identical pressureless backgrounds.
! Linear diagnostic. No radiation, supplementary invariants, AMR or halo.
module bimond_shared
  use iso_c_binding, only: dp=>c_double, c_int
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: bimond_shared_mode, bimond_shared_tracks, bimond_shared_matter
contains
  ! Psi,U,D,W are mean lapse and momentum, relative count and momentum.
  ! Integration variable log(a). Units c=1, rho includes 8*pi*G per sector.
  pure function slope(a,mass,vac,k,y) result(v)
    real(dp),intent(in) :: a,mass,vac,k,y(4)
    real(dp) :: v(4),rho,h,b,s
    rho=mass/a**3
    h=sqrt((rho+vac)/3)
    b=2*vac/rho
    s=2*b-1
    v(1)=rho*y(2)/(2*k*h)-y(1)
    v(2)=k*y(1)/h
    v(3)=-k*((b-1)/(b+1))*y(4)/(a*a*h)
    v(4)=k*(2*s/(s*s-3))*y(3)/h
  end function

  ! Output in the ordinary volume chart for both sectors. Differentiate
  ! the shift C = 3 H W/k - X D twice in cosmic time, including Hdot.
  pure subroutine chart_terms(a,mass,vac,k,box,d,w,c,cd,cdd,wdot,diff)
    real(dp),intent(in) :: a,mass,vac,k,box,d,w
    real(dp),intent(out) :: c,cd,cdd,wdot,diff(3)
    real(dp) :: rho,h,hd,b,s,sd,sdd,det,m,md,x,xd,xdd,f,fd,ddot,d2,w2
    rho=mass/a**3
    h=sqrt((rho+vac)/3)
    hd=-rho/2
    b=2*vac/rho
    s=2*b-1
    det=s*s-3
    sd=6*h*b
    sdd=6*b*(hd+3*h*h)
    m=(b-1)/(b+1)
    md=6*h*b/(b+1)**2
    x=-6/det
    xd=12*s*sd/det**2
    xdd=12*s*sdd/det**2-36*(s*s+1)*sd**2/det**3
    f=2*s/det
    fd=-2*(s*s+3)*sd/det**2
    ddot=-k*m*w/a**2
    wdot=k*f*d
    d2=-k*(md*w+m*wdot)/a**2-2*h*ddot
    w2=k*(fd*d+f*ddot)
    c=3*h*w/k-x*d
    cd=3*(hd*w+h*wdot)/k-xd*d-x*ddot
    cdd=3*(-3*h*hd*w+2*hd*wdot+h*w2)/k-xdd*d-2*xd*ddot-x*d2

    diff=[-d/k,m*w,a*a*(md*w+m*wdot)]/box
  end subroutine

  pure function project(a,mass,vac,k,box,y) result(amp)
    real(dp),intent(in) :: a,mass,vac,k,box,y(4)
    real(dp) :: amp(3,2),rho,h,c,cd,cdd,wdot,mean(3),diff(3)
    call chart_terms(a,mass,vac,k,box,y(3),y(4),c,cd,cdd,wdot,diff)
    rho=mass/a**3
    h=sqrt((rho+vac)/3)
    ! Each code time derivative is a^2 times a cosmic time derivative.
    mean(1)=(2*k*y(1)/(rho*a*a)-c/(2*k))/box
    mean(2)=(y(2)-a*a*cd/(2*k))/box
    mean(3)=a*a*(k*y(1)-a*a*(cdd+2*h*cd)/(2*k))/box
    amp(:,1)=mean+diff/2
    amp(:,2)=mean-diff/2
  end function

  ! Same linear equations in matter variables on the ordinary volume slice.
  ! q = [mean displacement, mean code drift, relative displacement, W/box].
  ! Store the difference explicitly. Tiny relative modes cannot be recovered
  ! by subtracting the two rounded displacements. At zero mobility the
  ! relative drift vanishes, but its canonical momentum is still needed.
  pure subroutine matter_rhs(a,mass,vac,k,box,q,rhs,amp)
    real(dp),intent(in) :: a,mass,vac,k,box,q(4)
    real(dp),intent(out) :: rhs(4)
    real(dp),intent(out),optional :: amp(3,2)
    real(dp) :: rho,h,c,cd,cdd,wdot,diff(3),mean(3),psi
    rho=mass/a**3
    h=sqrt((rho+vac)/3)
    call chart_terms(a,mass,vac,k,box,-k*box*q(3),box*q(4),c,cd,cdd,wdot,diff)
    ! Invert the mean count constraint at the current stage only.
    psi=rho*a*a*(box*q(1)+c/(2*k))/(2*k)
    mean(1:2)=q(1:2)
    mean(3)=a*a*(k*psi-a*a*(cdd+2*h*cd)/(2*k))/box
    rhs=[q(2),mean(3),diff(2),a*a*wdot/box]/(a*a*h)
    if(present(amp))then
       amp(:,1)=mean+diff/2
       amp(:,2)=mean-diff/2
    endif
  end subroutine

  integer(c_int) function bimond_shared_matter(a0,a1,mass,vac,box,mesh,mode,steps,state,amp) &
       bind(C,name="bimond_shared_matter") result(status)
    real(dp),value :: a0,a1,mass,vac,box
    integer(c_int),value :: mesh,steps
    integer(c_int),intent(in) :: mode(3)
    real(dp),intent(inout) :: state(4),amp(3,2)
    status=advance(a0,a1,mass,vac,box,mesh,mode,steps,state,amp,matter=.true.)
  end function

  ! One real longitudinal mode. Output feeds bimond_chart_fields_at.
  ! No inversion from mesh drifts at vanishing mobility. Caller keeps W.
  integer(c_int) function bimond_shared_mode(a0,a1,mass,vac,box,mesh,mode,steps,state,amp) &
       bind(C,name="bimond_shared_mode") result(status)
    real(dp),value :: a0,a1,mass,vac,box
    integer(c_int),value :: mesh,steps
    integer(c_int),intent(in) :: mode(3)
    real(dp),intent(inout) :: state(4),amp(3,2)
    status=advance(a0,a1,mass,vac,box,mesh,mode,steps,state,amp)
  end function

  ! Propagate the two longitudinal tracer displacements and coordinate
  ! drifts without projecting them back onto the metric solution. The
  ! acceleration comes from the metric at each RK stage. At linear order
  ! it is evaluated at the unperturbed Lagrangian label. The tracers do
  ! not source the metric independently. Time is dt_code = dt_cosmic/a**2.
  integer(c_int) function bimond_shared_tracks(a0,a1,mass,vac,box,mesh,mode,steps,state,tracks) &
       bind(C,name="bimond_shared_tracks") result(status)
    real(dp),value :: a0,a1,mass,vac,box
    integer(c_int),value :: mesh,steps
    integer(c_int),intent(in) :: mode(3)
    real(dp),intent(inout) :: state(4),tracks(3,2)
    real(dp) :: amp(3,2)
    ! Input rows are displacement and drift. The last row is output only.
    status=1
    if(.not.all(ieee_is_finite(tracks(1:2,:))))return
    status=advance(a0,a1,mass,vac,box,mesh,mode,steps,state,amp,tracks)
  end function

  pure function tracer_slope(a,mass,vac,k,box,y,q) result(v)
    real(dp),intent(in) :: a,mass,vac,k,box,y(4),q(2,2)
    real(dp) :: v(2,2),amp(3,2),clock
    amp=project(a,mass,vac,k,box,y)
    clock=1/(a*a*sqrt((mass/a**3+vac)/3))
    v(1,:)=clock*q(2,:)
    v(2,:)=clock*amp(3,:)
  end function

  integer(c_int) function advance(a0,a1,mass,vac,box,mesh,mode,steps,state,amp,tracks,matter) result(status)
    real(dp),intent(in) :: a0,a1,mass,vac,box
    integer(c_int),intent(in) :: mesh,steps,mode(3)
    real(dp),intent(inout) :: state(4)
    real(dp),intent(inout) :: amp(3,2)
    real(dp),intent(inout),optional :: tracks(3,2)
    logical,intent(in),optional :: matter
    logical :: use_matter
    real(dp) :: q(2,2),d1(2,2),d2(2,2),d3(2,2),d4(2,2)
    real(dp) :: hmin,scale,detmin
    real(dp) :: k,ds,a,amid,anext,s(2),y(4),v1(4),v2(4),v3(4),v4(4),trial(3,2)
    integer :: j
    status=1
    use_matter=.false.
    if(present(matter))use_matter=matter
    if(use_matter.and.present(tracks))return
    if(.not.all(ieee_is_finite([a0,a1,mass,vac,box,state])))return
    if(min(a0,mass,box)<=0.or.a1<a0.or.vac<0.or.mesh<4.or.steps<1)return
    if(all(mode==0).or.any(abs(real(mode,dp))>=mesh/2._dp))return
    k=2*acos(-1._dp)*norm2(real(mode,dp))/box
    s=4*vac*[a0,a1]**3/mass-1
    if(.not.all(ieee_is_finite([k,s])).or.k<=0)return
    ! s is nondecreasing and at least -1. Only the positive pole occurs.
    status=2
    if(s(1)<=sqrt(3._dp)+128*epsilon(1._dp).and.s(2)>=sqrt(3._dp)-128*epsilon(1._dp))return
    status=3
    y=state
    if(present(tracks))q=tracks(1:2,:)
    if(a1>a0)then
       ds=log(a1/a0)/steps
       if(.not.ieee_is_finite(ds).or.ds<=0)return
       ! Bound k/(aH), the relative mode rate and variation of the
       ! algebraic constraint over each step. Still require convergence.
       hmin=sqrt((mass/a1+vac*a0**2)/3)
       detmin=minval(abs(s*s-3))
       if(s(1)<=0.and.s(2)>=0)detmin=min(detmin,3._dp)
       scale=max(1._dp,k/hmin*sqrt(max(1._dp,2*maxval(abs(s))/detmin)), &
            6*maxval(abs(s))*(s(2)+1)/detmin)
       status=4
       if(.not.ieee_is_finite(scale).or.ds*scale>0.125_dp)return
       status=3
       a=a0
       do j=1,steps
          amid=a0*exp(ds*(j-0.5_dp))
          anext=a0*exp(ds*j)
          if(j==steps)anext=a1
          if(use_matter)then
             call matter_rhs(a,mass,vac,k,box,y,v1)
             call matter_rhs(amid,mass,vac,k,box,y+ds*v1/2,v2)
             call matter_rhs(amid,mass,vac,k,box,y+ds*v2/2,v3)
             call matter_rhs(anext,mass,vac,k,box,y+ds*v3,v4)
          else
             v1=slope(a,mass,vac,k,y)
             v2=slope(amid,mass,vac,k,y+ds*v1/2)
             v3=slope(amid,mass,vac,k,y+ds*v2/2)
             v4=slope(anext,mass,vac,k,y+ds*v3)
          endif
          if(present(tracks))then
             d1=tracer_slope(a,mass,vac,k,box,y,q)
             d2=tracer_slope(amid,mass,vac,k,box,y+ds*v1/2,q+ds*d1/2)
             d3=tracer_slope(amid,mass,vac,k,box,y+ds*v2/2,q+ds*d2/2)
             d4=tracer_slope(anext,mass,vac,k,box,y+ds*v3,q+ds*d3)
             q=q+ds*(d1+2*d2+2*d3+d4)/6
             if(.not.all(ieee_is_finite(q)))return
          endif
          y=y+ds*(v1+2*v2+2*v3+v4)/6
          if(.not.all(ieee_is_finite(y)))return
          a=anext
       enddo
    endif
    if(use_matter)then
       call matter_rhs(a1,mass,vac,k,box,y,v1,trial)
       if(.not.all(ieee_is_finite(v1)))return
    else
       trial=project(a1,mass,vac,k,box,y)
    endif
    if(.not.all(ieee_is_finite(trial)))return
    if(present(tracks))then
       tracks(1:2,:)=q
       tracks(3,:)=trial(3,:)
    endif
    state=y
    amp=trial
    status=0
  end function
end module
