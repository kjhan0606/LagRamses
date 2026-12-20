"""Infer exterior multipoles from finite apertures using the periodic lattice Green function."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.fft import irfftn

from peak_parent_taylor import (N, CUT, SAMPLES, B, lap, xyz, rows, kernels,
                                snapshot_density, potential, cut, blend, extra)


RADII = [56, 72, 96, 120, "box"]


def green():
    # Derivatives at the evaluation point, with coordinates measured from
    # there to the source. The first derivative changes sign under reflection.
    k = 1/lap
    k[0,0,0] = 0
    g = irfftn(k)
    def first(x,i):
        return .5*(np.roll(x,1,i)-np.roll(x,-1,i))
    u = [first(g,i) for i in range(3)]
    h = [np.roll(g,1,i)+np.roll(g,-1,i)-2*g for i in range(3)]
    for i,j in ((0,1),(0,2),(1,2)):
        h.append(first(u[i],j))
    # A unit cell source minus its uniform periodic background.
    src = np.full_like(g,-1/N**3)
    src[0,0,0]+=1
    np.testing.assert_allclose(sum(h[:3]),src,atol=1.e-15,rtol=0.)
    return [v.ravel() for v in u+h]


def components(delta, centre, bins, weights):
    # For a partial sum keep only the trace-free tidal field. The trace
    # from the periodic background of an incomplete excess is artificial.
    d = np.roll(delta,tuple(-centre),axis=(0,1,2)).ravel()
    a = np.array([np.bincount(bins,weights=v*d,minlength=len(RADII))
                  for v in weights]).cumsum(axis=1)
    assert a.shape==(9,len(RADII))
    h = a[[[3,6,7],[6,4,8],[7,8,5]]]
    h -= np.eye(3)[:,:,None]*np.trace(h,axis1=0,axis2=1)/3
    return a[:3].T, h.transpose(2,0,1)


def summary(data):
    output = {}
    for m in "ql":
        for r in (CUT,CUT+16):
            by_depth = {}
            for depth in RADII:
                a = [x for x in data if x["inner"]==m and x["cut"]==r and x["depth"]==depth]
                assert len(a)==72
                get = lambda k: np.array([x[k] for x in a])
                v=get("exact")
                n=np.linalg.norm(v)
                by_depth[depth] = {k:np.linalg.norm(get(k)-v)/n for k in
                                   ("limited","known_uniform","known_tide","complete")}
                by_depth[depth]["wrong_sign"]=int(np.sum(v*get("limited")<0))
            output[f"{m}_{r}"]=by_depth
    return output


def main():
    meta=json.loads(Path("summary.json").read_text())
    truth=json.loads(Path("response.json").read_text())
    assert truth["aexp"]==meta["aexp"]
    sites={s["sample_signs"]:np.array([int(s["i"+k]) for k in "xyz"]) for s in rows("pilot.tsv")}
    with open("response.csv") as f:
        ref={(r["site"],r["inner"],int(r["cut"]),float(r["sigma"]),int(r["r"])):r
             for r in csv.DictReader(f)}
    assert len(ref)==288
    offsets,d2,weights=kernels()
    idx=tuple(B+offsets)
    area=4*np.pi*np.array([r for s,r in SAMPLES])**2
    def measure(p):
        return (weights@np.bincount(d2,weights=extra(p)[idx]))/area
    base,density,factor={},{},{}
    for m in "ql":
        delta,info=snapshot_density(Path(m,"output_00001/data_00001.h5"))
        a=meta[m]
        assert all(a[k]==v for k,v in info.items())
        factor[m]=1.5*a["omega_m"]*a["aexp"]*a["gas_mass_code"]*a["acceleration_unit"]/N
        density[m]=delta
        p,_=potential(delta,a)
        base[m]={site:cut(p,c) for site,c in sites.items()}
        del p
    functions=green()
    d=(np.arange(N,dtype=int)+N//2)%N-N//2
    r2=d[:,None,None]**2+d[None,:,None]**2+d[None,None,:]**2
    bins=np.searchsorted(np.square(RADII[:-1]),r2.ravel())
    output=[]
    recovery={}
    for site,centre in sites.items():
        for radius in (CUT,CUT+16):
            mixed,_=blend(density["q"],density["l"],centre,radius)
            # Reversing the exchange negates the contrast change exactly
            # by linearity of the taper and mass compensation.
            g,h=components(mixed-density["q"],centre,bins,functions)
            del mixed
            for m,sign in (("q",1),("l",-1)):
                key=f"{site}_{m}_{radius}"
                full=truth["fields"][key]
                vec=g*sign*factor[m]
                mat=h*sign*factor[m]
                np.testing.assert_allclose(-vec[-1],full["delta_gn_ms2"],rtol=1e-8,atol=1e-24)
                np.testing.assert_allclose(-mat[-1],full["tide_ms2_per_cell"],rtol=1e-8,atol=1e-24)
                linear=[np.einsum("i,ixyz->xyz",v,xyz) for v in vec]
                quad=[.5*np.einsum("ij,ixyz,jxyz->xyz",t,xyz,xyz) for t in mat]
                p=base[m][site]
                original=measure(p)
                predict=lambda x,y:measure(p+x+y)-original
                complete=predict(linear[-1],quad[-1])
                recovery[key]={}
                for i,depth in enumerate(RADII):
                    partial=predict(linear[i],quad[i])
                    true_d=predict(linear[-1],quad[i])
                    true_h=predict(linear[i],quad[-1])
                    recovery[key][depth]=dict(g_error=np.linalg.norm(vec[i]-vec[-1])/np.linalg.norm(vec[-1]),
                        tide_error=np.linalg.norm(mat[i]-mat[-1])/np.linalg.norm(mat[-1]))
                    for j,(s,r) in enumerate(SAMPLES):
                        old=ref[site,m,radius,s,r]
                        np.testing.assert_allclose(complete[j],float(old["combined"])-float(old["original"]),
                                                   rtol=1e-8,atol=1.e-23)
                        output.append(dict(site=site,inner=m,cut=radius,depth=depth,sigma=s,r=r,
                            exact=float(old["delta_full"]),limited=partial[j],known_uniform=true_d[j],
                            known_tide=true_h[j],complete=complete[j]))
            print(site,radius,flush=True)
    with open("reach.csv","x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(output[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(output)
    Path("reach.json").write_text(json.dumps(dict(aexp=meta["aexp"],cell_kpc=truth["cell_kpc"],
        units="m/s^2",groups=summary(output),recovery=recovery),allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    main()
