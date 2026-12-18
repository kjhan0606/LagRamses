"""Vary only the long-wave support in one 1600 Mpc/h periodic parent."""
import json
from pathlib import Path
import numpy as np
from scipy.fft import irfftn,rfftn,set_workers
from scipy.ndimage import maximum_filter
from peak_external_field import C,H,OMEGA,solve
from qumond_parent_spectra import spline

N=256
L=1600.
F=2*np.pi/L
R=L/N
meta=json.loads(Path("music/normalization.json").read_text())
assert meta["redshift"]==99 and meta["omega_m"]==meta["omega_b"]==OMEGA
k=F*np.sqrt(np.arange(1,112**2+1))
amp=np.sqrt(meta["force_pnorm"]*F**3*k**meta["nspec"])
q,l=[amp*spline(np.loadtxt(f"music/{b}/transfer_z99.dat"),col,k)
     for b,col in (("q",2),("l",6))]

def draw(seed):
    f=np.rint(N*np.fft.fftfreq(N)).astype(int)
    s=f[:,None,None]**2+f[None,:,None]**2+np.arange(129)**2
    idx=np.where((s>0)&(s<=112**2))
    j=s[idx]
    coord=(f[idx[0]],f[idx[1]],idx[2])
    w=rfftn(np.random.default_rng([20261218,1600,839,seed]).standard_normal((N,)*3))[idx]/N**1.5
    return coord,j,w*q[j-1],w*l[j-1]*(.315/OMEGA)

def evaluate(packed,n,sites=None):
    coord,j,baryon,matter=packed
    step=n//N
    half=np.zeros((n,n,n//2+1),complex)
    def real(values):
        half[coord]=n**3*values
        return irfftn(half)
    short=j>=16**2
    if sites is None:
        assert n==N
        d=real(baryon*short*np.exp(-.5*(F*R)**2*j))
        sites=np.argwhere((d>=2*d.std())&(d==maximum_filter(d,3,mode='wrap')))
        assert len(sites)>0
        del d
    center=step*sites
    f=2*np.pi*np.fft.fftfreq(n,d=L/n)
    axes=(f[:,None,None],f[None,:,None],f[None,None,:n//2+1])
    k2=sum(v*v for v in axes)
    k2[0,0,0]=np.inf
    k2[n//2,:,:]=k2[:,n//2,:]=k2[:,:,n//2]=np.inf
    def gravity(delta):
        src=1j*C*delta/(H*F*j)
        return [real(c*src) for c in coord]
    def inward(g):
        return sum(v[tuple(((center-d)%n).T)]-v[tuple(((center+d)%n).T)]
                   for v,d in zip(g,step*np.eye(3,dtype=int)))/6
    def force(g):
        return inward(solve(g,np.zeros(3),axes,k2))
    kernel=C*sum(c*np.sin(F*R*c) for c in coord)/(3*H*F*j)
    def linear(delta):
        return real(delta*kernel)[tuple(center.T)]
    base=gravity(baryon*short)
    ns=inward(base)
    qs=force(base)
    np.testing.assert_allclose(ns,linear(baryon*short),atol=1e-13,rtol=1e-10)
    del base
    result=dict(newton_short=ns,q_short=qs,lcdm_short=linear(matter*short))
    for largest in (200,400,800,1600):
        use=j>=(L//largest)**2
        long=use&~short
        g=gravity(baryon*long)
        nl=inward(g)
        ql=force(g)
        ext=np.sqrt(sum(v[tuple(center.T)]**2 for v in g))
        del g
        g=gravity(baryon*use)
        total=force(g)
        np.testing.assert_allclose(inward(g)-nl,ns,atol=1e-13,rtol=1e-10)
        del g
        model=linear(matter*use)
        np.testing.assert_allclose(model,inward(gravity(matter*use)),atol=1e-13,rtol=1e-10)
        for name,v in dict(q_increment=total-ql,q_total=total,q_long=ql,lcdm=model,
                           newton_total=ns+nl,external=ext).items():
            result[f"{name}_{largest}"]=v
    assert all(np.isfinite(v).all() for v in result.values())
    return sites,result

def summarize(data):
    qs=data['q_short']
    pos=qs>0
    rows=[]
    for largest in (200,400,800,1600):
        inc,total,lcdm,ext=[data[f"{name}_{largest}"] for name in ('q_increment','q_total','lcdm','external')]
        rows.append(dict(max_wavelength=largest,sites=len(qs),inward_short=int(pos.sum()),
                         inward_increment=int(sum(inc>0)),outward_total=int(sum(total<0)),
                         opposite_lcdm=int(sum(total*lcdm<0)),external_median=float(np.median(ext)),
                         response_p10_50_90=np.percentile(inc[pos]/qs[pos],[10,50,90]).tolist()))
    return rows

def main():
    cases=[]
    arrays={}
    for seed in range(8):
        packed=draw(seed)
        sites,data=evaluate(packed,N)
        arrays[f"sites_{seed}"]=sites
        arrays.update({f"{name}_seed{seed}":v for name,v in data.items()})
        cases.append(summarize(data))
        if seed==0:
            _,fine=evaluate(packed,512,sites)
            convergence={name:dict(relative_l2=float(np.linalg.norm(v-fine[name])/np.linalg.norm(fine[name])),
                                   sign_flips=int(sum(v*fine[name]<0))) for name,v in data.items()}
            arrays.update({f"fine_{name}":v for name,v in fine.items()})
        print('checked',seed,len(sites),flush=True)
        del packed
    combined={name:np.concatenate([arrays[f"{name}_seed{i}"] for i in range(8)]) for name in data}
    np.savez_compressed('forces.npz',**arrays)
    Path('summary.json').write_text(json.dumps(dict(combined=summarize(combined),cases=cases,
        convergence=convergence),indent=2,allow_nan=False)+'\n')

if __name__=="__main__":
    with set_workers(4):
        main()
