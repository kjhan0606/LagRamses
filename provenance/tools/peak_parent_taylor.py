"""How much of the QUMOND monopole response comes from a uniform external field?"""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.fft import irfftn, rfftn

from peak_parent_exchange import CUT, N, SAMPLES, kernels, rows, snapshot_density
from peak_parent_exterior import blend

A0 = 1.2e-10
B = CUT + 2
axis = np.arange(-B, B+1)
xyz = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"))
modes = -4*np.sin(np.pi*np.arange(N)/N)**2
lap = modes[:,None,None] + modes[None,:,None] + modes[None,None,:N//2+1]
lap[0,0,0] = 1


def potential(delta, meta):
    # p = phi / physical cell width. Its first difference has acceleration units.
    norm = 1.5*meta["omega_m"]*meta["aexp"]*meta["gas_mass_code"]*meta["acceleration_unit"]/N
    src = (delta-delta.mean())*norm
    f = rfftn(src)/lap
    f[0,0,0] = 0
    p = irfftn(f)
    residual = np.linalg.norm(laplacian(p)-src)/np.linalg.norm(src)
    assert residual < 1.e-9
    return p, residual


def laplacian(p):
    return sum(np.roll(p,1,i)+np.roll(p,-1,i)-2*p for i in range(3))


def cut(p, centre):
    return p[np.ix_(*[(c+axis)%N for c in centre])]


def expansion(change):
    # Taylor expansion in cell coordinates. Cross derivatives commute.
    def at(offset):
        return change[tuple(B+offset)]
    e = np.eye(3,dtype=int)
    d = np.array([.5*(at(i)-at(-i)) for i in e])
    h = np.empty((3,3))
    for i, u in enumerate(e):
        for j, v in enumerate(e):
            if i == j:
                h[i,j] = at(u)+at(-u)-2*at(0*u)
            else:
                h[i,j] = .25*(at(u+v)+at(-u-v)-at(u-v)-at(-u+v))
    np.testing.assert_allclose(h,h.T,atol=1e-24,rtol=1e-10)
    trace = np.trace(h)
    assert abs(trace) < 1e-22
    h -= np.eye(3)*trace/3
    linear = np.einsum("i,ixyz->xyz", d, xyz)
    quad = .5*np.einsum("ij,ixyz,jxyz->xyz", h, xyz, xyz)
    return linear, quad, -d, -h, trace


def extra(p):
    # Divergence of the phantom flux. The outer two layers are discarded.
    # The enclosed flux of the second Poisson solution follows from its source.
    g = [.5*(np.roll(p,-1,k)-np.roll(p,1,k)) for k in range(3)]
    result = np.zeros_like(p)
    for i in range(3):
        normal = np.roll(p,-1,i)-p
        mag = np.sqrt(normal**2 + sum((.5*(g[j]+np.roll(g[j],-1,i)))**2
                                      for j in range(3) if j != i))
        ratio = np.divide(A0, mag, out=np.zeros_like(mag), where=mag>0)
        flux = normal*2*ratio/(1+np.sqrt(1+4*ratio))
        result += flux-np.roll(flux,1,i)
    return result


def control():
    x,y,z = xyz
    p = (3*x-4*y+z + x*y + (x*x-z*z)/2)*1.e-13
    linear,quad,_,_,_ = expansion(p)
    np.testing.assert_allclose(linear+quad,p,rtol=0,atol=2e-25)
    s = (slice(2,-2),)*3
    assert np.max(abs(laplacian(p)[s])) < 1.e-24
    assert np.max(abs(extra(linear)[s])) < 1.e-23
    assert not extra(np.zeros_like(p)).any()


def main():
    control()
    sites = {r["sample_signs"]:np.array([int(r["i"+k]) for k in "xyz"]) for r in rows("pilot.tsv")}
    meta = json.loads(Path("summary.json").read_text())
    assert len(sites)==6
    old = {}
    if Path("exterior.csv").exists():
        with open("exterior.csv") as stream:
            for r in csv.DictReader(stream):
                old[r["site"],r["inner"],int(r["cut_cells"]),float(r["sigma_cells"]),int(r["radius_cells"])] = r
        assert len(old)==96
    with open("exchange.csv") as stream:
        ref = {(r["site"],float(r["sigma_cells"]),int(r["radius_cells"])):r for r in csv.DictReader(stream)}
    assert len(ref)==72
    offsets,d2,weights = kernels()
    area = 4*np.pi*np.array([r for s,r in SAMPLES])**2
    idx = tuple(B+offsets)
    def mean_flux(source):
        return (weights@np.bincount(d2,weights=source[idx]))/area
    density,base,checks = {},{},{}
    for m in "ql":
        delta,data = snapshot_density(Path(m,"output_00001/data_00001.h5"))
        assert all(v==meta[m][k] for k,v in data.items())
        density[m]=delta
        p,checks[m]=potential(delta,meta[m])
        base[m]={site:cut(p,c) for site,c in sites.items()}
        del p
    output=[]
    diag={}
    for site,centre in sites.items():
        for radius in (CUT,CUT+16):
            for m,other in (("q","l"),("l","q")):
                key=f"{site}_{m}_{radius}"
                mixed,coef=blend(density[m],density[other],centre,radius)
                full,checks[key]=potential(mixed,meta[m])
                swapped = cut(full,centre)
                del full,mixed
                p = base[m][site]
                change = swapped-p
                u,t,d,h,trace = expansion(change)
                gas=mean_flux(laplacian(p))
                # Define the Newtonian term by the original gas map for all variants.
                # Its equality is checked independently for the full exchanged map.
                np.testing.assert_allclose(mean_flux(laplacian(swapped)),gas,rtol=1e-9,atol=1e-24)
                f0,fu,ft,fut,fx=[mean_flux(extra(v)) for v in (p,p+u,p+t,p+u+t,swapped)]
                diag[key]=dict(delta_gn_ms2=d.tolist(),tide_ms2_per_cell=h.tolist(),
                               original_trace=trace, compensation=coef)
                for j,(s,r) in enumerate(SAMPLES):
                    a = ref[site,s,r]
                    dm=float(a["cdm"])
                    np.testing.assert_allclose([gas[j],gas[j]+f0[j]],
                        [float(a["gas_"+m]),float(a["q"+m])],rtol=1e-9,atol=1e-24)
                    if old and site in ("l_PP","q_PP"):
                        past=old.pop((site,m,radius,s,r))
                        np.testing.assert_allclose(gas[j]+fx[j],float(past["exchanged_q"]),rtol=1e-9,atol=1.e-24)
                    output.append(dict(site=site,inner=m,cut=radius,sigma=s,r=r,
                        radius_kpc=r*meta[m]["cell_kpc"],gas=gas[j],cdm=dm,
                        original=gas[j]+f0[j],full=gas[j]+fx[j],uniform=gas[j]+fu[j],
                        tidal=gas[j]+ft[j],combined=gas[j]+fut[j],
                        delta_full=fx[j]-f0[j],delta_uniform=fu[j]-f0[j],
                        delta_tidal=ft[j]-f0[j],interaction=fut[j]-fu[j]-ft[j]+f0[j],
                        higher=fx[j]-fut[j],gap_before=f0[j]-dm,gap_after=fx[j]-dm,
                        gap_uniform=fu[j]-dm,gap_combined=fut[j]-dm))
                print(key,flush=True)
    assert not old and len(output)==288
    with open("response.csv","x",newline="") as stream:
        w=csv.DictWriter(stream,fieldnames=list(output[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(output)
    result = dict(aexp=meta["aexp"],cell_kpc=meta["q"]["cell_kpc"],max_residual=max(checks.values()),
                  units="m/s^2",fields=diag,groups={})
    for sample in ("PP","other","all"):
        for m in "ql":
            for radius in (CUT,CUT+16):
                data=[o for o in output if o["inner"]==m and o["cut"]==radius and
                      (sample=="all" or (sample=="PP")==o["site"].endswith("_PP"))]
                y=np.array([o["delta_full"] for o in data])
                rel=lambda k: np.linalg.norm([o[k] for o in data])/np.linalg.norm(y)
                errors=lambda k: np.linalg.norm([o[k]-o["full"] for o in data])/np.linalg.norm(y)
                result["groups"][f"{sample}_{m}_{radius}"]=dict(
                    n=len(data), uniform_error=errors("uniform"),tidal_error=errors("tidal"),
                    combined_error=errors("combined"),interaction=rel("interaction"),
                    flips=sum(int(o["gap_before"]*o["gap_after"]<0) for o in data),
                    wrong_uniform=sum(int(o["gap_uniform"]*o["gap_after"]<0) for o in data),
                    wrong_combined=sum(int(o["gap_combined"]*o["gap_after"]<0) for o in data))
    Path("response.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
