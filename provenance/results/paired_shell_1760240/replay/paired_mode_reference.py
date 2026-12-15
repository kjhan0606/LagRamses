"""Independent NumPy reproduction of the response in a 25 Mpc/h periodic box."""
from pathlib import Path
import csv
import json
import numpy as np

def fft(x):
    return np.fft.fftn(x)/x.size

def get_modes(r, *, divide_first=False):
    n=len(r)//32
    # Sum disjoint offsets along each axis.
    b=sum(r[i::n,j::n,k::n] for i,j,k in np.ndindex(n,n,n))/n**3
    return fft(b/b.mean()-1.) if divide_first else fft((b-b.mean())/b.mean())

def grid(n):
    v=np.arange(n)
    v[v>=n//2]-=n
    return np.meshgrid(v,v,v,sparse=True,indexing="ij")

def predict(rho,clock,m,cutoff=7):
    # Use full complex arrays in z,y,x order. Recover the continuous seed
    # from the averages on 64^3 cells. Compute the projected flux independently.
    if rho.shape!=(64,64,64):
        raise ValueError("Wrong initial mesh")
    a=clock[0,1]
    length=float(np.float32(25/.6736))*3.085677581491367e22
    hubble=float(np.float32(67.36))*1000/3.085677581491367e22
    wave=2*np.pi/(length*a)
    span=(clock[-1,3]-clock[0,3])/hubble
    p=grid(64)
    k2=sum(i*i for i in p)
    hit=(k2>0)&(k2<=cutoff**2)
    j=np.array([np.broadcast_to(i,k2.shape)[hit] for i in p])
    h=fft(rho/rho.mean()-1)[hit]
    x=np.zeros((m,m,m),complex)
    x[tuple(j)]=h*np.prod(np.exp(1j*np.pi*j*(1./m-1./64))/np.sinc(j/64),axis=0)
    kk=grid(m)
    k2=sum(i*i for i in kk)
    skip=(k2==0)
    for i in kk:
        skip|=i==-m//2
    k2[skip]=1
    gas=1+np.fft.ifftn(x).real*m**3
    accel=1.5*float(np.float32(.0493017))*hubble**2/a**3
    force=[np.fft.ifftn(1j*u*x/k2).real*m**3*accel/wave for u in kk]
    mag=np.sqrt(sum(f*f for f in force))
    strength=np.sqrt(.25+np.divide(1.2e-10,mag,out=np.zeros_like(mag),where=mag>0))-.5
    # Solve for the additional potential at every non-Nyquist mode.
    pot=sum(fft(f*strength)*u for f,u in zip(force,kk))/k2
    pot[skip]=0.
    del force,x,mag,strength
    div=0.
    for u in kk:
        g=np.fft.ifftn(pot*u).real*m**3
        div=div+fft(g*gas)*(1j*wave*u)
    result=np.zeros((32,)*3,complex)
    p=grid(32)
    sel=sum(i*i for i in p)<=225
    j=np.array([np.broadcast_to(i,sel.shape)[sel] for i in p])
    fac=np.prod(np.sinc(j/32)*np.exp(1j*np.pi*j*(1./32-1./m)),axis=0)
    result[sel]=-.5*span**2*div[tuple(j)]*fac
    return result

def norm(x):
    return np.sqrt(np.sum(x.real*x.real+x.imag*x.imag))

def metrics(x,y):
    return [norm(x),norm(y),norm(x-y)/norm(y),
            np.sum(x.real*y.real+x.imag*y.imag)/(norm(x)*norm(y))]

def read(name):
    with open(name) as f:
        return list(csv.DictReader(f))

def verify(data,row,keys):
    ref=[float(row[k]) for k in keys.split()]
    np.testing.assert_allclose(data,ref,rtol=3.e-9,atol=4.e-16)

def report():
    d={}
    for seed in ("archive","dense"):
        for n in (32,64):
            with np.load(f"{seed}_{n}.npz") as f:
                initial,newton,qumond=[get_modes(f[k]) for k in ("initial","newtonian","qumond")]
                d[seed,n]={"initial":initial,"newtonian":newton,"qumond":qumond,"D":qumond-newton}
                if n==64:
                    for m in (64,128):
                        d[seed,n][m]=predict(f["initial"],f["clock"],m)
                    clock=f["clock"]
    meta=json.loads(Path("clock.json").read_text())
    np.testing.assert_allclose(1./clock[-1,1]-1,meta["final_z"],rtol=2.e-14)
    k2=sum(i*i for i in grid(32))
    def window(band):
        lo,hi=map(int,band.split("_"))
        return (k2>lo*lo)&(k2<=hi*hi)
    amplitudes=read("amplitudes.csv")
    for row in amplitudes:
        f=d[row["seed"],int(row["base"])]
        v=window(row["band"])
        i,n,q,g=(f[key][v] for key in ("initial","newtonian","qumond","D"))
        verify([v.sum(),norm(i),norm(n),norm(q),norm(n-i),norm(q-i),norm(g),norm(n-i)/norm(g),
                norm(g)/norm(f["D"][window("0_7")])],row,
               "modes initial newtonian qumond growth_N growth_Q difference newtonian_growth_over_gap gap_over_long")
    checks=read("contrasts.csv")
    for row in checks:
        name,t=row["label"],row["variant"]
        if name=="transfer":
            x,y=d["archive",int(t)]["D"],d["dense",int(t)]["D"]
        else:
            f=d[t,64]
            x,y={"grid_32_over_64":(d[t,32]["D"],f["D"]),
                 "taylor_grid_64_over_128":(f[64],f[128]),"taylor_over_gap":(f[128],f["D"])}[name]
        v=window(row["band"])
        verify(metrics(x[v],y[v]),row,"norm reference relative cosine")
    if (len(amplitudes),len(checks))!=(16,32):
        raise ValueError("Incomplete measurements")
    print("Verified 16 amplitude rows and 32 complex vector comparisons.")
    base=d["dense",32]
    with np.load("extended_32.npz") as added:
        i,n,q=[get_modes(added[k]) for k in ("initial","newtonian","qumond")]
        with np.load("dense_32.npz") as orig:
            np.testing.assert_array_equal(added['clock'],orig['clock'])
    # Replay the original normalization order as well. For very small
    # differences compare both paths before division by the response norm.
    def direct(label):
        with np.load(label) as data:
            return [get_modes(data[k],divide_first=True) for k in ("initial","newtonian","qumond")]
    i7,n7,q7=direct("dense_32.npz")
    i15,n15,q15=direct("extended_32.npz")
    extra_rows=0
    for row in read("endpoint.csv"):
        if row["pair"]=="j7_vs_j15":
            extra_rows+=1
            s=window(row["band"])
            new=q[s]-n[s]
            added_rms=norm(i[s]-base["initial"][s])
            verify([added_rms,norm(i[s]),norm(n[s]-i[s]),norm(q[s]-i[s]),norm(n[s]),norm(q[s]),
                    norm(base["D"][s]),norm(new)],row,
                    "initial_added initial growth_N growth_Q rms_N rms_Q norm reference")
            prior=q7[s]-n7[s]
            full=q15[s]-n15[s]
            ratios=[norm(i15[s]-i7[s])/norm(full),*metrics(prior,full)]
            verify(ratios,row,"added_over_gap norm reference relative cosine")
            # Bound discrepancies for any subset by the sum of the full vector shifts.
            bound=norm(base["D"]-(q7-n7))+norm((q-n)-(q15-n15))
            diff=abs(norm(base["D"][s]-new)-norm(prior-full))
            seed_bound=norm(base["initial"]-i7)+norm(i-i15)
            seed_diff=abs(added_rms-norm(i15[s]-i7[s]))
            if (bound>4.e-16 or seed_bound>4.e-16 or diff>bound+1.e-19
                    or seed_diff>seed_bound+1.e-19):
                raise ValueError("Discrepancy exceeds the measured normalization difference")
            print(row["band"],"RMS roundoff in numerator and full-vector limit",
                  diff,bound,seed_diff,seed_bound,"relative shift",norm(base["D"][s]-new)/norm(new),ratios[-2])
    if extra_rows!=4:
        raise ValueError("Missing cutoff comparison")
    print("Verified all four cutoff comparisons on the 32 base mesh.")
    f=d["dense",64]
    with open("shells.csv","x") as file:
        out=csv.writer(file,lineterminator="\n")
        out.writerow(("upper","count","gap","newtonian_growth","prediction","mesh","taylor","cosine"))
        for j in range(1,16):
            s=window(f"{j-1}_{j}")
            gap=f["D"][s]
            t=f[128][s]
            m=metrics(t,gap)
            out.writerow([j,s.sum(),norm(gap),norm(f["newtonian"][s]-f["initial"][s]),
                          norm(t),norm(d["dense",32]["D"][s]-gap)/norm(gap),m[2],m[3]])

if __name__=="__main__":
    report()
