"""Conditional cold-disc m=2 forcing and the projected complex third harmonic."""
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.special import ndtri
from ddo133_velocity import grid, FACT
from ddo133_mass import TASKS, GASES, LIGHTS, MESHES, RADII, NATIVE, KPC
from ddo133_weights import OUTER, SINE, write_csv

R=RADII[OUTER]*KPC
P=np.arange(4096)*2*np.pi/4096
UNIT=np.array([np.cos(P),np.sin(P)])
XY=R[:,None]*UNIT[:,None,:]
E2=np.exp(-2j*P)
def modes(plane,pitch,ref):
    pos=XY/pitch+(plane.shape[-1]-1)/2
    f=np.array([map_coordinates(g,pos,order=1,cval=np.nan) for g in plane])*FACT
    # Positive radial forcing points outwards. The stored monopole is inward.
    r,t=np.einsum("ij,ikj->kj",UNIT,f),np.einsum("ij,ikj->kj",UNIT[::-1]*np.array([[-1],[1]]),f)
    np.testing.assert_allclose(-r[:,::16].mean(1),ref[NATIVE[OUTER]]*FACT,rtol=1e-10,atol=1e-10)
    return -r.mean(1),2*(r*E2).mean(1),2*(t*E2).mean(1)

def response(v,fr,ft,pattern,damping):
    # Linear radial and tangential Euler equations with drag on peculiar speeds.
    omega=v/R
    slope=np.gradient(v,R,axis=-1,edge_order=2)+omega
    z=damping*omega+2j*(omega-pattern)
    det=z*z+2*omega*slope
    u=(z*fr+2*omega*ft)/det
    w=(z*ft-slope*fr)/det
    # Re[(w cos phi + u sin phi) exp(2 i phi)] times sin(inclination).
    c3=SINE*.5*(w-1j*u)
    amp=np.max(np.sqrt(abs(u)**2+abs(w)**2)/v,axis=-1)
    return np.concatenate([c3.real,-c3.imag],axis=-1),amp,np.min(slope/omega,axis=-1)

def check():
    v=R*18.
    fr=2+3j
    ft=-1+2j
    y,_,_=response(v,fr,ft,4.,.25)
    z=4.5+28j
    u,w=np.linalg.solve([[z,-36],[36,z]],[fr,ft])
    los=SINE*np.real((u*UNIT[1]+w*UNIT[0])*np.exp(2j*P))
    coef=2*np.mean(los*np.exp(-3j*P))
    np.testing.assert_allclose(y,np.repeat([coef.real,-coef.imag],6),rtol=0,atol=1.e-12)

def residual(A,N):
    U,s,_=np.linalg.svd(N,full_matrices=False)
    U=U[:,s>s[0]*1.e-11]
    return A-U@(U.T@A)

def projectors(i):
    for beam in ("robust","natural"):
        with np.load(Path("provenance/results/ddo133_joint_modes_1753940/products")/f"{i}_{beam}.npz") as z:
            a=z["transfer"]
            edge=a@z["edge"]
            x=a[:,12:]
            first=a[:,:12]
            free=residual(x,first)
            np.testing.assert_allclose(free.T@free,np.linalg.inv(z["covariance"][12:,12:]),atol=1.e-10,rtol=1.e-10)
            both=residual(x,np.column_stack([first,edge]))
            yield beam,free,both

def run(base,out):
    check()
    out.mkdir()
    rows=[]
    vectors={}
    for task,(ml,i) in enumerate(TASKS):
        ops=list(projectors(i))
        with np.load(base/f"ddo133_mass_1753409_{task}/products/planes.npz") as data:
            for light in LIGHTS:
                labels,h=grid(float(data[light+"_mass"]),ml,"assigned")
                h=h[:,NATIVE[OUTER]]
                for gas in GASES:
                    for mesh,(box,n) in MESHES.items():
                        key=f"{light}_{gas}_{mesh}_"
                        (q,qr,qt),(b,br,bt)=[modes(data[key+m+"_plane"],box/n,data[key+m+"_mean"][1]) for m in ("q","g")]
                        v2=b*R+h
                        v2[0]=q*R
                        if not np.isfinite(v2).all() or np.min(v2)<=0:
                            raise ValueError("Invalid background")
                        v=np.sqrt(v2)
                        fr=np.broadcast_to(br,v.shape).copy()
                        ft=np.broadcast_to(bt,v.shape).copy()
                        fr[0],ft[0]=qr,qt
                        fields=[]
                        for speed in (0.,5.,10.):
                            for drag in (.2,.5):
                                y,amp,stability=response(v,fr,ft,speed,drag)
                                if not np.isfinite(y).all():
                                    raise ValueError("Invalid response")
                                fields.append(y)
                                delta=y[0]-y[1:]
                                for beam,free,both in ops:
                                    raw=np.linalg.norm(delta,axis=1)
                                    d=np.linalg.norm(delta@free.T,axis=1)
                                    e=np.linalg.norm(delta@both.T,axis=1)
                                    if np.any(e>d+1.e-10):
                                        raise ValueError("Projection increased distance")
                                    for j,(name,ds,dc) in enumerate(labels[1:]):
                                        ampmax=max(amp[0],amp[j+1])
                                        kmin=min(stability[0],stability[j+1])
                                        rows.append(dict(task=task,ml=ml,light=light,gas=gas,mesh=mesh,
                                            pattern=speed,drag=drag,beam=beam,halo=name,ds=ds,dc=dc,
                                            max_amp=ampmax,min_slope=kmin,weak=int(kmin>0 and ampmax<.2),
                                            intrinsic=raw[j],free_first=d[j],free_edge=e[j],sigma90=e[j]/(2*ndtri(.9))))
                        vectors[f"{task}_{key}"]=np.stack(fields)
        print("task",task,flush=True)
    if len(rows)!=144*6*2*18:
        raise ValueError("Incomplete forecast")
    write_csv(out/"forecast.csv",rows)
    np.savez_compressed(out/"modes.npz",**vectors)
    for beam in ("robust","natural"):
        for family in ("nfw","dc14"):
            sample=[r for r in rows if r["beam"]==beam and r["halo"]==family and r["mesh"]=="fine"]
            weak=[r for r in sample if r["weak"]]
            print(beam,family,len(weak),len(sample))
            if weak:
                for field in ("intrinsic","free_first","free_edge","sigma90"):
                    print(field,*np.percentile([r[field] for r in weak],[0,50,100]))
                print("above 1",sum(r["sigma90"]>=1 for r in weak))
if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
