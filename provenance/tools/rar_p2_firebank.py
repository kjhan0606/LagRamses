"""Construct paired mocks on every mass-compatible WALLABY map, before fitting."""
import json
from itertools import combinations
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,".")
from fixed import ARCSEC, KPC, G, nfw, read, write
from bank import N, templates, ins, counterfactual


def load(name):
    return np.load(name+".npz", allow_pickle=False)


def project(v,adj,table,grid):
    j = np.floor((v-grid[0])/.125).astype(int)
    assert j.min()>=0 and j.max()+1<len(grid)
    z = table[j]+(table[j+1]-table[j])*((v-grid[j])/.125)[...,None]
    return (adj@z).reshape(len(v),-1)


rgrid = np.arange(1,2001)/100.
donors = ["m11q","m11i","m11e","m11h","m11d","m11b"]
models = ["QUMOND","NFW",*donors]
halo,star_mass = {},{}
for j,name in enumerate(donors,2):
    host = json.loads(Path(name+".json").read_text())
    assert host["run"].split("_")[0]==name and host["last_clean_kpc"]>=20.
    star_mass[j] = host["Mstar90"]
    with load(name) as z:
        np.testing.assert_array_equal(z["radius"][:2000],rgrid)
        assert not z["coarse_count"][:2000].any()
        halo[j] = z["dm_mass"][:2000]
        assert np.all(np.diff(halo[j])>=0)

forces,bank,ops,screen = map(load,("force","bank","operator","screened"))
rng = np.random.default_rng(20261220)
sigmas = rng.choice(ins.SIGMAS,4096)
offset = rng.normal(0.,5.,4096)
n = 2*N
splits = [slice(None,N),slice(N,N+N//2),slice(N+N//2,None)]
archive = dict(models=models)
checks,limits,pairs = [],[],[]
for row in read("selection"):
    tag,i,name,prior = [row[k] for k in ("batch","index","name","prior")]
    key = i+"_"+prior
    raw = bank[key+"_indices"]
    assert len(raw)==len(np.unique(raw))==n
    order = json.loads(Path(tag+"-contract.json").read_text())["candidate_order"]
    prefix = f"candidate{order.index(name)}_{prior}_"
    with load(tag+"-draws") as src:
        d,h,c = [src[prefix+k][raw] for k in ("distance_mpc","halo_mass_msun","concentration")]
    star, = [float(r["enclosed_stellar_mass_per_DA_Mpc2"]) for r in read(tag+"_stellar")
             if r["name"]==name and r["prior"]==prior and r["template_lines"]=="1"]
    radial,radius,view,intensity,slope,adj,dv = [ops[k+i] for k in
        ("radial","radius","view","intensity","slope","adj","dv")]
    assert adj.shape==(int(row["rings"]),len(radial)) and radial.max()<=forces["radius"][-1]
    info = {(float(r["half_width"]),int(r["satellite"]),int(r["pgc"]))
                         for r in read("contributions") if r["name"]==name and r["policy"]=="cover"}
    (half,satellite,pgc), = info
    metadata = dict(key=key,name=name,pgc=pgc,satellite=satellite)
    _,grid,tables = templates(float(dv),half)
    C = bank[i+"_autocorrelation_hanning"]
    assert C.shape==(7*len(adj),)*2
    b,q = [np.interp(radial,np.r_[0.,forces["radius"]],np.r_[0.,a])*KPC/1.e6
           for a in forces[key+"_fine"]]
    old = screen[key].reshape(2,2,n,-1)
    real = np.full((len(models),n,len(C)),np.nan)
    smooth = np.full((len(models),2,n,len(C)),np.nan)
    real[:2],smooth[1] = old[0],old[1]
    mass = np.zeros((len(models),n),bool)
    for j in halo:
        mass[j] = abs(np.log10(star*d*d/star_mass[j]))<=.3
    Rmax = d*radius.max()*1.e3/ARCSEC
    clean = (Rmax<=20.) & (d*radius.min()*1.e3/ARCSEC>=rgrid[0])
    use = mass & clean
    # A split already too small for a single donor cannot support a pair.
    eligible = [j for j in halo if min(use[j,u].sum() for u in splits)>=40]
    active = np.flatnonzero(use[eligible].any(axis=0))
    print(key,eligible,len(active),flush=True)
    err,serr = 0.,0.
    positive,covered = np.zeros_like(use),np.zeros_like(use)
    for t in active:
        idx = raw[t]
        s = sigmas[idx]
        r = d[t]*radius*1.e3/ARCSEC
        v2 = np.stack([r*q,r*b+nfw(h[t:t+1],c[t:t+1],r[None])[0]])+s*s*slope
        assert v2.min()>0
        a = np.sqrt(v2)
        ref = counterfactual(a,intensity,radial)[1]
        z = project(np.vstack((a,ref))*view+offset[idx],adj,tables[s],grid).reshape(2,2,-1)
        err = max(err,abs(z[0]-old[0,:,t]).max())
        serr = max(serr,abs(z[1]-old[1,:,t]).max())
        for j in eligible:
            if not use[j,t]:
                continue
            w2 = r*b+G*np.interp(r,rgrid,halo[j])/r+s*s*slope
            assert np.isfinite(w2).all()
            if w2.min()<=0:
                continue
            positive[j,t] = True
            w = np.sqrt(w2)
            v = w*view+offset[idx]
            if abs(v).max()+6*s+2*dv>half:
                continue
            covered[j,t] = True
            smooth_pair = counterfactual(np.stack([a[0],w]),intensity,radial)[1]
            y = smooth_pair*view+offset[idx]
            if abs(y).max()+6*s+2*dv>half:
                continue
            flat = project(np.vstack((v,y)),adj,tables[s],grid)
            real[j,t],smooth[j,:,t] = flat[0],flat[1:]
    assert err<1.e-8 and serr<1.e-8
    valid = np.isfinite(real).all(axis=-1) & np.isfinite(smooth).all(axis=(1,3))
    assert not valid[2:][~use[2:]].any()
    checks.append(dict(**metadata,n=len(active),max_full=err,max_smooth=serr,
                       median_logmass=np.median(np.log10(star*d*d)),median_Rmax=np.median(Rmax)))
    for j in halo:
        limits.append(dict(**metadata,halo=models[j],mass=mass[j].sum(),radii=clean.sum(),
                           joint=use[j].sum(),evaluated=int(j in eligible),positive=positive[j].sum(),
                           covered=covered[j].sum(),valid=valid[j].sum()))
    for j,k in combinations(halo,2):
        joint = use[j]&use[k]
        good = valid[j]&valid[k]
        sizes = [good[u].sum() for u in splits]
        pairs.append(dict(**metadata,first=models[j],second=models[k],joint=joint.sum(),
                          evaluated=int(j in eligible and k in eligible),valid=good.sum(),
                          train=sizes[0],cal=sizes[1],test=sizes[2],score=int(min(sizes)>=40)))
        if i=="4" and prior=="constant_sfr_broad" and (j,k)==(2,3):
            assert sizes==[335,196,176]
    if eligible:
        for label,obj in dict(raw=raw,valid=valid,real=real,smooth=smooth,cov=C).items():
            archive[key+"_"+label] = obj
assert len(checks)==14 and len(pairs)==210
write("limits",limits)
write("pairs",pairs)
write("check",checks)
np.savez_compressed("spectra.npz",**archive)
print("FIRE_BANK_VERIFIED")
