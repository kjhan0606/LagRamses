"""Phase-aware DDO 133 velocity peaks and quadratic Euler terms at fixed gas pressure."""
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import map_coordinates
from ddo133_gradient import read, RESULTS, TASKS, grid, MESHES, OUTER, RADII, write_csv
from ddo133_mass import KPC, DENSE
from ddo133_fourfold import P,UNIT,FACT,SINE

ANGLES=np.arange(2048)*2*np.pi/2048
RINGS=RADII[OUTER]


def sample(plane,r,pitch):
    pos=r[:,None]*UNIT[:,None,:]/pitch+(plane.shape[-1]-1)/2
    a,b=np.array([map_coordinates(g,pos,order=1,cval=np.nan) for g in plane])*FACT
    forces=np.stack((a*UNIT[0]+b*UNIT[1],b*UNIT[0]-a*UNIT[1]))
    return -forces[0].mean(1),{m:2*(forces*np.exp(-1j*m*P)).mean(-1) for m in (2,4)}


def solve(r,v,m,F):
    omega=v/r
    k=np.gradient(v,r,edge_order=2)+omega
    z=.5*omega+1j*m*(omega-10.)
    matrix=np.stack([np.stack([z,-2*omega],-1),np.stack([k,z],-1)],-2)
    x=np.linalg.solve(matrix,F.T[...,None])
    np.testing.assert_allclose((matrix@x)[...,0].T,F,atol=1.e-10,rtol=1.e-11)
    return x[...,0].T


def field(coef,deriv=False):
    return sum(np.real(x[...,None]*np.exp(1j*m*ANGLES)*(1j*m if deriv else 1))
               for m,x in coef.items())


def advect(r,coef):
    u,w=field(coef)
    ur,wr=np.gradient([u,w],r,axis=1,edge_order=2)
    up,wp=field(coef,True)
    return np.stack((u*ur+w*(up-w)/r[:,None],u*wr+w*(wp+u)/r[:,None]))


def harmonic(a,m):
    return 2*(a*np.exp(-1j*m*ANGLES)).mean(-1)


def los3(coef):
    u,w=field(coef)
    y=harmonic(SINE*(u*np.sin(ANGLES)+w*np.cos(ANGLES)),3)
    ref=SINE*.5*(coef[2][1]-1j*coef[2][0]+coef[4][1]+1j*coef[4][0])
    np.testing.assert_allclose(y,ref,atol=1.e-11)
    return y


def evaluate(r,v,F):
    lin={m:solve(r,v,m,F[m]) for m in (2,4)}
    env=sum(np.linalg.norm(x,axis=0) for x in lin.values())/v
    peak=np.linalg.norm(field(lin),axis=0).max(1)/v
    # Taylor bound on the norm at the peak via projection onto its own direction.
    bound=peak+.5*(np.pi/len(ANGLES))**2*sum(m*m*np.linalg.norm(x,axis=0)
                                              for m,x in lin.items())/v
    assert np.all(peak<=env+1.e-12)
    acc=advect(r,lin)
    forcing=field(F)
    ratio=np.linalg.norm(acc,axis=(0,2))/np.linalg.norm(forcing,axis=(0,2))
    # Only orders two and four can project onto intrinsic LOS order three.
    second={m:solve(r,v,m,-harmonic(acc,m)) for m in (2,4)}
    return env,peak,bound,ratio,los3(lin),los3(second)


def run(base,out):
    # Uniform Cartesian streaming gives zero advective acceleration.
    u=np.ones(6)
    np.testing.assert_allclose(advect(RINGS,{1:np.stack([u,1j*u])}),0.,atol=1.e-12)
    refs=read(RESULTS/"ddo133_domain_1754053/products/diagnostics.csv")
    ids={int(t["index"]) for t in refs}
    choices=[t for t in read(RESULTS/"ddo133_support_1754018/products/selected.csv") if int(t["index"]) in ids]
    assert len(choices)==6 and {(t["task"],t["light"],t["gas"]) for t in choices}=={("5","extended","robust")}
    profiles={t["profile"]:np.array([float(t[f"p{int(a)}"]) for a in RINGS])
              for t in read(RESULTS/"ddo133_gradient_1754035/products/slopes.csv")
              if t["gas"]=="robust" and t["profile"].endswith("deg2")}
    records,summary=[],[]
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned")
        models=[("qumond",45,0)]+[("dc14",int(t["index"]),labels.index(("dc14",float(t["ds"]),float(t["dc"])))) for t in choices]
        for mesh,(box,n) in MESHES.items():
            for step in (11.,5.5,1.):
                a=np.arange(110.,165.01,step)
                idx=np.searchsorted(a,RINGS)
                np.testing.assert_array_equal(a[idx],RINGS)
                di=np.searchsorted(DENSE,a)
                np.testing.assert_array_equal(DENSE[di],a)
                r=a*KPC
                fields={m:sample(data[f"extended_robust_{mesh}_{m}_plane"],r,box/n) for m in ("q","g")}
                for profile,p in profiles.items():
                    slope=np.polyval(np.polyfit(np.log(RINGS),p,1),np.log(a))
                    np.testing.assert_allclose(slope[idx],p,atol=1.e-11)
                    for law,i,j in models:
                        mono,F=fields["q" if not j else "g"]
                        v=np.sqrt(mono*r+h[j,di]-64*slope)
                        env,peak,upper,ratio,y,dy=[x[idx] for x in evaluate(r,v,F)]
                        if step==11:
                            old,=[t for t in refs if (int(t["index"]),t["mesh"],t["law"],t["profile"],t["edge"])
                                  ==(i,mesh,law,profile,"2")]
                            np.testing.assert_allclose(env.max(),float(old["peak"]),atol=1.e-11,rtol=0)
                        key=dict(mesh=mesh,step=step,profile=profile,law=law,index=i)
                        for k,ring in enumerate(RINGS):
                            records.append(dict(**key,ring=ring,envelope=env[k],peak=peak[k],upper=upper[k],
                                quad_force_ratio=ratio[k],linear_real=y[k].real,linear_imag=y[k].imag,
                                correction_real=dy[k].real,correction_imag=dy[k].imag))
                        if not j:
                            q,dq=y,dy
                        else:
                            d=q-y
                            shift=dq-dy
                            summary.append(dict(**key,gap=np.linalg.norm(d),shift=np.linalg.norm(shift),
                                relative=np.linalg.norm(shift)/np.linalg.norm(d),corrected=np.linalg.norm(d+shift)))
    assert len(records)==756 and len(summary)==108
    out.mkdir()
    write_csv(out/"rings.csv",records)
    write_csv(out/"separation.csv",summary)
    stats=[]
    for mesh in MESHES:
        for step in (11.,5.5,1.):
            group=[s for s in summary if s["mesh"]==mesh and s["step"]==step]
            q=[s for s in records if s["mesh"]==mesh and s["step"]==step and s["law"]=="qumond"]
            stats.append(dict(mesh=mesh,step=step,peak=max(s["upper"] for s in q),
                quad132=max(s["quad_force_ratio"] for s in q if s["ring"]==132),
                quadmax=max(s["quad_force_ratio"] for s in q),
                min_shift=min(s["relative"] for s in group),max_shift=max(s["relative"] for s in group)))
    write_csv(out/"summary.csv",stats)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
