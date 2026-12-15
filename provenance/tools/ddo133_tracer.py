"""Short-time nonlinear isothermal tracer disc in prescribed DDO 133 gravity."""
from pathlib import Path
import sys
import numpy as np
from ddo133_gradient import read, RESULTS, TASKS, grid, MESHES, write_csv
from ddo133_mass import KPC, DENSE
from ddo133_fourfold import SINE
from ddo133_phase import sample, RINGS

CS=8.
MYR=1.022712165e-3  # km/s * Myr in kpc


def evolve(a,n,mono,F,halo,profile,amp,blocks=3,relative_face=False,*,min_steps=0,reservoir=False,joint=False,samples_per_block=1,ramp_myr=5.,projector=None,density_observer=None,extra_force=None):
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
    drag=.5*V/r
    force=amp*sum(np.real(f[...,None]*np.exp(1j*m*phi)) for m,f in F.items())
    eq=np.stack((rho,0*rho,rho*r*V))
    # Evolve deviations from radial equilibrium. Angular momentum is inertial.
    def rhs(q,t,dt):
        d,p,j=eq+q
        assert d.min()>0
        u=p/d
        v=j/(d*r)
        w=v-10*r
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
    steps=int(np.ceil(10*MYR*np.max((CS+15)/dr+(np.abs(V-10*r)+CS+15)/(r*dp))/.45))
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
                i,l=np.unravel_index(np.argmax(np.abs(mom/den)/dr+np.abs(ang/(r*den)-10*r)/(r*dp)),den.shape)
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


def run(base,out,blocks=3,extra=()):
    p,=[t for t in read(RESULTS/"ddo133_gradient_1754035/products/slopes.csv")
        if t["gas"]=="robust" and t["profile"]=="pad2_deg2"]
    fit=np.polyfit(np.log(RINGS/132),[float(p[f"p{int(a)}"]) for a in RINGS],1)
    audit,rows,summary,split=[],[],[],[]
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned")
        j=labels.index(("dc14",-.15,-.11))
        for mesh,pad,da,n in [("fine",0,2,64),("fine",0,1,128),("fine",0,.5,256),
                              ("fine",12,1,128),("base",0,1,128),("wide",0,1,128),*extra]:
            box,cells=MESHES[mesh]
            a=np.arange(88-pad,186+pad+.01,da)
            di=np.searchsorted(DENSE,a)
            np.testing.assert_array_equal(a,DENSE[di])
            values={}
            for law,m,index in [("qumond","q",0),("dc14","g",j)]:
                mono,F=sample(data[f"extended_robust_{mesh}_{m}_plane"],a*KPC,box/cells)
                for amp in (0.,-.01,.01,1.):
                    for v,stats in evolve(a,n,mono,F,h[index,di],fit,amp,blocks):
                        meta=dict(mesh=mesh,pad=pad,step=da,nphi=n,myr=stats["myr"])
                        audit.append(dict(**meta,law=law,amp=amp,**{k:x for k,x in stats.items() if k!="myr"}))
                        values[law,amp,stats["myr"]]=v
            # On a forced disc, folding halo gravity into the monopole must
            # reproduce the split-source result. An equilibrium test alone
            # cannot expose an omitted source proportional to delta density.
            total=mono+h[j,di]/(a*KPC)
            for replay,stats in evolve(a,n,total,F,np.zeros_like(total),fit,1.,blocks):
                original=values["dc14",1.,stats["myr"]]
                np.testing.assert_allclose(replay,original,rtol=0,atol=1.e-10)
                if stats["max_fraction"]<=1.000001 or not np.any(abs(original)>1.e-6):
                    raise ValueError("Inactive perturbation in gravity split test")
                split.append(dict(mesh=mesh,pad=pad,step=da,nphi=n,myr=stats["myr"],
                                  peak_difference=max(abs(original-replay))))
            for time in range(10,10*blocks+1,10):
                meta=dict(mesh=mesh,pad=pad,step=da,nphi=n,myr=time)
                def gap(amp):
                    return values["qumond",amp,time]-values["dc14",amp,time]
                linear=(gap(.01)-gap(-.01))/.02
                full=gap(1.)
                norm=np.linalg.norm
                summary.append(dict(**meta,linear=norm(linear),full=norm(full),
                    shift=norm(full-linear),relative=norm(full-linear)/norm(linear)))
                for i,ring in enumerate(RINGS):
                    q,d=[values[law,1.,time][i] for law in ("qumond","dc14")]
                    rows.append(dict(**meta,ring=ring,q_real=q.real,q_imag=q.imag,d_real=d.real,d_imag=d.imag,
                                     tangent_real=linear[i].real,tangent_imag=linear[i].imag))
    assert len(split)==(6+len(extra))*blocks
    out.mkdir()
    write_csv(out/"split.csv",split)
    write_csv(out/"audit.csv",audit)
    write_csv(out/"rings.csv",rows)
    write_csv(out/"summary.csv",summary)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
