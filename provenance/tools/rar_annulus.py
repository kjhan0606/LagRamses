"""Isothermal annulus with prescribed forcing. Radii a in arcsec."""
import numpy as np

CS=8.
MYR=1.022712165e-3  # km/s * Myr in kpc


def evolve(a,n,mono,F,halo,profile,amp,blocks=3,relative_face=False,*,KPC,SINE,RINGS,min_steps=0,reservoir=False,joint=False,samples_per_block=1,ramp_myr=5.,projector=None,density_observer=None,extra_force=None,pattern=10.,damping=.5):
    if not np.isfinite(ramp_myr) or ramp_myr<=0:
        raise ValueError("Positive ramp duration required")
    r=a[:,None]*KPC
    dr=r[1,0]-r[0,0]
    dp=2*np.pi/n
    phi=dp*np.arange(n)
    x=np.log(r/(132*KPC))
    if callable(profile):
        rho,slope=profile(a[:,None])
        assert rho.shape==slope.shape==r.shape and np.all(rho>0)
    else:
        b,c=profile
        rho=np.exp(-.5*b*x*x-c*x)
        slope=b*x+c
    # halo stores squared speed. Both equilibrium and density perturbations
    # feel the same inward acceleration in the prescribed external potential.
    inward=mono[:,None]+halo[:,None]/r
    speed2=inward*r-CS**2*slope
    if not np.all(speed2>0):
        raise ValueError(f"No rotating equilibrium at {a[np.argmin(speed2)]} arcsec")
    V=np.sqrt(speed2)
    drag=damping*V/r
    force=amp*sum(np.real(f[...,None]*np.exp(1j*m*phi)) for m,f in F.items())
    eq=np.stack((rho,0*rho,rho*r*V))
    # Evolve deviations from radial equilibrium. Angular momentum is inertial.
    def rhs(q,t,dt):
        d,p,j=eq+q
        assert d.min()>0
        u=p/d
        v=j/(d*r)
        w=v-pattern*r
        sr=np.abs(u)+CS
        sp=np.abs(w)+CS
        cfl=dt*np.max(sr/dr+sp/(r*dp))
        if not np.isfinite(cfl):
            raise ValueError("Nonfinite wave speed")
        if cfl>=.65:
            return None
        speed=np.maximum(sr[:-1],sr[1:])
        if relative_face:
            # Reconstruct both states on the same equilibrium at the face.
            # Density scales multiplicatively, velocity deviations add.
            rf=r[:-1]+dr/2
            df=np.sqrt(rho[:-1]*rho[1:])
            vf=.5*(V[:-1]+V[1:])
            def side(s,sign):
                den=df*(d[s]/rho[s])
                vel=u[s]
                ell=rf*(vf+(v[s]-V[s]))
                flux=den*(vel+sign*speed)
                return np.stack((flux,flux*vel+CS**2*(den-df),flux*ell))
            face=.5*(side(slice(None,-1),1)+side(slice(1,None),-1))
        else:
            fr=np.stack((p,p*u+CS**2*q[0],j*u))
            face=.5*(fr[:,:-1]+fr[:,1:]-speed*np.diff(q,axis=1))
        flux=np.zeros((3,len(r)+1,n))
        flux[:,1:-1]=face*(r[:-1]+dr/2)
        flux[1,0]=CS**2*q[0,0]*(r[0]-dr/2)
        flux[1,-1]=CS**2*q[0,-1]*(r[-1]+dr/2)
        if reservoir:
            # Exterior ghost state is local equilibrium. Outward normals
            # reverse at the inner face. Use the full radial Rusanov flux
            # minus equilibrium pressure, with angular momentum per area.
            for i,sign in ((0,-1),(-1,1)):
                inside=np.stack((p[i],p[i]*u[i]+CS**2*q[0,i],j[i]*u[i]))
                flux[:,i]=.5*(inside+sign*sr[i]*q[:,i])*(r[i]+sign*dr/2)
        fp=np.stack((d*w,p*w,j*w+r*CS**2*d))
        right=.5*(fp+np.roll(fp,-1,2)-np.maximum(sp,np.roll(sp,-1,1))*(np.roll(q,-1,2)-q))
        change=-(np.diff(flux,axis=1)/dr+(right-np.roll(right,1,2))/dp)/r
        # Optional polar acceleration in the rotating frame, evaluated at both RK stages.
        applied=force if extra_force is None else force+amp*extra_force(t)
        g,h=applied*min(t/(ramp_myr*MYR),1.)
        change[1]+=(d*v**2-rho*V**2+CS**2*q[0])/r-q[0]*inward+d*g-drag*p
        torque=r*d*(h-drag*(v-V))
        change[2]+=torque
        net=(flux[:,0]-flux[:,-1]).sum(axis=1)/dr
        return change,np.array([net[0],net[2],(torque*r).sum()])
    q=np.zeros((3,len(r),n))
    steps=int(np.ceil(10*MYR*np.max((CS+15)/dr+(np.abs(V-pattern*r)+CS+15)/(r*dp))/.45))
    steps=max(steps,min_steps)
    if samples_per_block < 1 or steps % samples_per_block:
        raise ValueError("Sample cadence must divide steps per 10 Myr")
    dt=10*MYR/steps
    impulse=np.zeros(3)
    accepted=0
    deepest=0
    def advance(t,end,h,level):
        nonlocal q,impulse,accepted,deepest
        first=rhs(q,t,h)
        second=None if first is None else rhs(q+h*first[0],end,h)
        if second is None:
            if level>=10:
                den,mom,ang=eq+q
                i,l=np.unravel_index(np.argmax(np.abs(mom/den)/dr+np.abs(ang/(r*den)-pattern*r)/(r*dp)),den.shape)
                raise RuntimeError(f"CFL failure at {t/MYR} Myr, a={a[0]}, amp={amp}, ring={a[i]}, az={l}, fraction={den[i,l]/rho[i,0]}, u={mom[i,l]/den[i,l]}, v={ang[i,l]/(r[i,0]*den[i,l])}")
            mid=(t+end)/2
            advance(t,mid,h/2,level+1)
            advance(mid,end,h/2,level+1)
            return
        f,z=first
        g,y=second
        q+=.5*h*(f+g)
        impulse+=.5*h*(z+y)
        accepted+=1
        deepest=max(deepest,level)
    for k in range(blocks*steps):
        advance(k*dt,(k+1)*dt,dt,0)
        if (k+1)%(steps//samples_per_block):
            continue
        d,p,j=eq+q
        mass=abs((q[0]*r).sum()-impulse[0])/(n*(rho*r).sum())
        angular=abs((q[2]*r).sum()-impulse[1]-impulse[2])/(n*(eq[2]*r).sum())
        assert max(mass,angular)<1.e-11 and d.min()>0
        u=p/d
        v=j/(r*d)-V
        # Project at fixed pattern orientation for each elapsed time.
        los=SINE*(u*np.sin(phi)+v*np.cos(phi))
        third=2*(los*np.exp(-3j*phi)).mean(1)
        target=np.interp(RINGS,a,third)
        if joint:
            # Restore the pressure-supported background before projection.
            total=los+SINE*V*np.cos(phi)
            first=2*(total*np.exp(-1j*phi)).mean(1)
            np.testing.assert_allclose(first,SINE*V[:,0]+2*(los*np.exp(-1j*phi)).mean(1),atol=1e-11,rtol=0)
            np.testing.assert_allclose(third,2*(total*np.exp(-3j*phi)).mean(1),atol=1e-11,rtol=0)
            target=np.stack((np.interp(RINGS,a,first),target))
        if density_observer is not None:
            density_observer(d.copy())
        if projector is not None:
            target=projector(u,v+V)
        if amp==0:
            assert np.max(np.abs(q))<1.e-10
        yield target,dict(myr=10*(k+1)//steps if samples_per_block==1 else 10*(k+1)/steps,steps=accepted,nominal=k+1,depth=deepest,mass_error=mass,
            mass_exchange=impulse[0]/(n*(rho*r).sum()),angular_exchange=impulse[1]/(n*(eq[2]*r).sum()),
            angular_error=angular,min_fraction=(d/rho).min(),max_fraction=(d/rho).max(),
            max_radial=np.abs(u).max(),max_tangential=np.abs(v).max())
