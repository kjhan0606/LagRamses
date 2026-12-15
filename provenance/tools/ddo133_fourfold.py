"""Measure m=4 contamination of the LOS third harmonic and its m=5 companion."""
import json
import sys
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
from ddo133_weights import (radio, LIGHT, axes, INCLINATION_DEG, positions, CASES,
                           CENTER, covariances, beam_weights, rays, ANGLES)
from ddo133_mode_forecast import (R, RADII, OUTER, UNIT, P, XY, map_coordinates, FACT,
    grid, TASKS, MESHES, LIGHTS, GASES, SINE, NATIVE, residual, ndtri, write_csv)

RESULTS=Path("provenance/results")
D90=2*ndtri(.9)


def basis(phi):
    return np.column_stack([f(m*phi) for m in (1,3,5) for f in (np.cos,np.sin)])


def operators(sky,flux,p3,i):
    name,pa=CASES[i]
    rot=axes(INCLINATION_DEG,pa)
    xy=positions(sky,p3 if name=="p3" else CENTER,rot)
    for beam in ("robust","natural"):
        W,ok=beam_weights(xy.T,flux,rays(),covariances(rot)[beam],cutoff=5.)
        assert ok.all()
        used=np.unique(W.indices)
        W=W[:,used]
        x,y=xy[:,used]
        rad=np.hypot(x,y)
        phi=np.arctan2(y,x)
        nodes=RADII[OUTER]
        b=np.column_stack([np.interp(rad,nodes,v) for v in np.eye(6)])
        h=basis(phi)
        X=(h[:,:,None]*b[:,None,:]).reshape(len(rad),36)
        theta=np.arange(ANGLES)*2*np.pi/ANGLES
        L=np.kron(basis(theta).T*2/ANGLES,np.eye(6)).reshape(6,6,ANGLES,6).transpose(0,1,3,2).reshape(36,-1)
        A=L@(W@X)
        edges=np.column_stack([np.clip((nodes[0]-rad)/11,0,1),np.clip((rad-nodes[-1])/11,0,1)])
        guard=L@(W@(h[:,:2,None]*edges[:,None,:]).reshape(len(rad),4))
        with np.load(RESULTS/f"ddo133_joint_modes_1753940/products/{i}_{beam}.npz") as z:
            np.testing.assert_allclose(A[:24,:24],z["transfer"],atol=1.e-11,rtol=0.)
            np.testing.assert_allclose(guard[:24],z["transfer"]@z["edge"],atol=1.e-10,rtol=0.)
        nuisance=np.column_stack((A[:,:12],guard))
        both=residual(A[:,12:],nuisance)
        short=residual(A[:24,12:],nuisance[:24])
        clean=residual(A[:,12:24],np.column_stack((nuisance,A[:,24:])))
        yield beam,short,both,clean


def forces(plane,pitch,ref):
    pos=XY/pitch+(plane.shape[-1]-1)/2
    f=np.array([map_coordinates(g,pos,order=1,cval=np.nan) for g in plane])*FACT
    radial,tangent=np.einsum("ij,ikj->kj",UNIT,f),-UNIT[1]*f[0]+UNIT[0]*f[1]
    np.testing.assert_allclose(-radial[:,::16].mean(1),ref[NATIVE[OUTER]]*FACT,atol=1.e-10,rtol=1.e-10)
    return -radial.mean(1),{m:2*(np.stack([radial,tangent])*np.exp(-1j*m*P)).mean(-1) for m in (2,4)}


def solve(v,m,fr,ft,speed,drag):
    omega=v/R
    k=np.gradient(v,R,axis=-1,edge_order=2)+omega
    z=drag*omega+1j*m*(omega-speed)
    det=z*z+2*omega*k
    u=(z*fr+2*omega*ft)/det
    w=(z*ft-k*fr)/det
    def pack(c):
        return .5*SINE*np.concatenate((c.real,-c.imag),axis=-1)
    return pack(w+1j*u),pack(w-1j*u),np.hypot(abs(u),abs(w))/v,k/omega


def check():
    for m in (2,4):
        lo,hi,_,_=solve(18*R,m,2+3j,-1+2j,4.,.25)
        z=4.5+14j*m
        u,w=np.linalg.solve([[z,-36],[36,z]],[2+3j,-1+2j])
        los=SINE*np.real((u*UNIT[1]+w*UNIT[0])*np.exp(1j*m*P))
        for n,expected in ((m-1,lo),(m+1,hi)):
            c=2*np.mean(los*np.exp(-1j*n*P))
            np.testing.assert_allclose(expected,np.repeat([c.real,-c.imag],6),atol=1.e-12,rtol=0.)


def run(base,images,out):
    check()
    sky,f,_,_=radio(images,"robust")
    p3=SkyCoord(*json.loads((LIGHT/"geometry.json").read_text())["p3_icrs_deg"],unit="deg")
    ops=[list(operators(sky[f>0],f[f>0],p3,i)) for i in range(4)]
    rows=[]
    with np.load(RESULTS/"ddo133_mode_forecast_1753959/products/modes.npz") as old:
        for task,(ml,i) in enumerate(TASKS):
            with np.load(base/f"ddo133_mass_1753409_{task}/products/planes.npz") as data:
                for light in LIGHTS:
                    labels,h=grid(float(data[light+"_mass"]),ml,"assigned")
                    for gas in GASES:
                        for mesh,(box,n) in MESHES.items():
                            key=f"{light}_{gas}_{mesh}_"
                            (q,Q),(b,B)=[forces(data[key+t+"_plane"],box/n,data[key+t+"_mean"][1]) for t in ("q","g")]
                            v2=b*R+h[:,NATIVE[OUTER]]
                            v2[0]=q*R
                            v=np.sqrt(v2)
                            parent=old[f"{task}_{key}"]
                            for idx,(speed,drag) in enumerate([(s,g) for s in (0.,5.,10.) for g in (.2,.5)]):
                                def model(m):
                                    ft=np.broadcast_to(B[m][:,None,:],(2,19,6)).copy()
                                    ft[:,0]=Q[m]
                                    return solve(v,m,*ft,speed,drag)
                                _,a,e2,st=model(2)
                                x,y,e4,_=model(4)
                                np.testing.assert_allclose(a,parent[idx],atol=1.e-10,rtol=0.)
                                def delta(t):
                                    return t[:1]-t[1:]
                                signal=np.column_stack((delta(a+x),delta(y)))
                                weak=(st.min(1)>0)&((e2+e4).max(1)<.2)
                                prior=(st.min(1)>0)&(e2.max(1)<.2)
                                for beam,short,both,clean in ops[i]:
                                    def sig(d,op):
                                        return np.linalg.norm(d@op.T,axis=1)/D90
                                    orig=sig(delta(a),short[:,:12])
                                    mixed=sig(signal,short)
                                    joint=sig(signal,both)
                                    prof=sig(delta(a+x),clean)
                                    if np.any(joint+1.e-10<np.maximum(mixed,prof)) or not np.isfinite(joint).all():
                                        raise ValueError("Invalid nested recovery")
                                    for j,(halo,ds,dc) in enumerate(labels[1:]):
                                        rows.append(dict(task=task,light=light,gas=gas,mesh=mesh,pattern=speed,drag=drag,
                                            beam=beam,halo=halo,ds=ds,dc=dc,old=int(prior[0] and prior[j+1]),
                                            weak=int(weak[0] and weak[j+1]),original=orig[j],mixed=mixed[j],
                                            joint=joint[j],free5=prof[j]))
    assert len(rows)==31104
    summary=[]
    for mesh in MESHES:
        for beam in ("robust","natural"):
            for halo in ("nfw","dc14"):
                sub=[r for r in rows if (r["mesh"],r["beam"],r["halo"])==(mesh,beam,halo)]
                valid=[r for r in sub if r["weak"]]
                if mesh=="fine":
                    assert sum(r["old"] for r in sub)==1602
                for col in ("original","mixed","joint","free5"):
                    v=np.array([r[col] for r in valid])
                    summary.append(dict(mesh=mesh,beam=beam,halo=halo,metric=col,total=len(sub),
                        weak=len(v),median=np.median(v),maximum=v.max(),above1=(v>=1).sum()))
    out.mkdir()
    write_csv(out/"summary.csv",summary)
    write_csv(out/"pairs.csv",rows)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
