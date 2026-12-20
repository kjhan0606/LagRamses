"""Project mass-matched FIRE dark profiles through five H I operators at fixed brightness."""
import json
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0,".")
import annular
from beam import operators
from bank import N, counterfactual, templates, ins
from fixed import G, KPC, ARCSEC, read, write

def load(file):
    return np.load(file+".npz",allow_pickle=False)

def meta(file):
    return json.loads(Path(file+".json").read_text())

bank, ops, sky, ring, free, force = map(load,("bank","operator","screened","conditional","mixtures","force"))
stars = read("stellar")+read("stellar2")
profiles = {}
grid_r = np.arange(1,2001)/100
for halo in ("m11q","m11i","m11e"):
    desc = meta("host" if halo=="m11q" else halo)
    assert desc["run"].split("_")[0]==halo
    data = load("enclosed" if halo=="m11q" else halo)
    np.testing.assert_array_equal(data["radius"][:2000],grid_r)
    assert not data["coarse_count"][:2000].any()
    profiles[halo] = desc["Mstar90"],data["dm_mass"][:2000]
rng = np.random.default_rng(20261220)
sigmas = rng.choice(ins.SIGMAS,4096)
offsets = rng.normal(0.,5.,4096)
storage,summary,cache = {},[],{}
annular.diagnostics = []
for row in read("selection"):
    i,name,prior,tag = int(row["index"]),row["name"],row["prior"],row["batch"]
    key = f"{i}_{prior}"
    raw = bank[key+"_indices"]
    assert len(np.unique(raw))==2*N
    radial,radius,view,intensity,slope,adj,dv = [
        ops[f"{k}{i}"] for k in ("radial","radius","view","intensity","slope","adj","dv")]
    order = meta(tag+"-contract")["candidate_order"]
    d = load(tag+"-draws")[f"candidate{order.index(name)}_{prior}_distance_mpc"][raw]
    star, = [float(r["enclosed_stellar_mass_per_DA_Mpc2"]) for r in stars
             if r["template_lines"]=="1" and r["prior"]==prior and r["name"]==name]
    mass = star*d*d
    size = (d*radius.max()*1.e3/ARCSEC<=20.) & (d*radius.min()*1.e3/ARCSEC>=.01)
    b,q = [np.interp(radial,np.r_[0.,force["radius"]],np.r_[0.,v])*KPC/1.e6 for v in force[key+"_fine"]]
    half, = {float(r["half_width"]) for r in read("contributions") if r["name"]==name and r["policy"]=="cover"}
    _,grid,tables = templates(float(dv),half)
    C = bank[f"{i}_autocorrelation_hanning"]
    assert len(C)==7*len(adj)
    print(key,name,flush=True)
    for halo,(stellar,dm) in profiles.items():
        matched = abs(np.log10(mass/stellar))<=.3
        before = np.flatnonzero(size & matched)
        valid,signals = [],[]
        failed_v = failed_window = 0
        for t in before:
            r = d[t]*radius*1.e3/ARCSEC
            s = sigmas[raw[t]]
            v2 = np.stack((r*q,r*b+G*np.interp(r,grid_r,dm)/r))+s*s*slope
            assert np.isfinite(v2).all() and v2[0].min()>0
            if v2[1].min()<=0:
                failed_v += 1
                continue
            v = counterfactual(np.sqrt(v2),intensity,radial)[:2]*view+offsets[raw[t]]
            if np.max(abs(v))+6*s+2*dv>half:
                failed_window += 1
                continue
            if i not in cache:
                aa = annular.conditional(row,i,adj,intensity,radial,view).reshape(3,*adj.shape)
                bb = operators(row,ops,[]).reshape(3,*adj.shape)
                cache[i] = (np.concatenate((aa[[0,2]],bb[[2]],aa[[1]],bb[[1]]),axis=0),
                            row["strength"])
            A,strength = cache[i]
            assert strength==row["strength"]
            j = np.floor((v-grid[0])/.125).astype(int)
            assert j.min()>=0 and j.max()+1<len(grid)
            table = tables[s]
            z = table[j]+(table[j+1]-table[j])*((v-grid[j])/.125)[...,None]
            signals.append((A.reshape(-1,len(view))@z).reshape(2,2,5,len(C)))
            valid.append(t)
        ids = np.array(valid,int)
        counts = np.histogram(ids,bins=[0,N,N+N//2,2*N])[0]
        error = 0.
        if len(ids):
            y = np.stack(signals)
            assert np.isfinite(y).all()
            if key not in storage:
                expected = np.stack([a.reshape(2,2,2*N,-1)[0] for a in
                    (sky[key],ring[key][1],free[key+"_8"],ring[key][0],free[key+"_1"])],axis=2)
                storage[key] = expected
                storage[key+"_raw"] = raw
                storage[key+"_C"] = C
            error = abs(y[:,0,0]-storage[key][0,ids]).max()
            assert error<1.e-8,error
            storage[key+"_"+halo+"_ix"] = ids
            storage[key+"_"+halo] = y
        assert len(before)==len(ids)+failed_v+failed_window
        summary.append(dict(index=i,name=name,prior=prior,halo=halo,stellar_match=matched.sum(),
                        radius_match=size.sum(),both=len(before),velocity_fail=failed_v,
                        window_fail=failed_window,train=counts[0],cal=counts[1],test=counts[2],
                        qualified=int(min(counts)>=40),max_qumond_error=error))
        print(halo,len(before),counts,flush=True)
assert len(summary)==42
write("support",summary)
np.savez_compressed("halo.npz",**storage)
print("HALO_LIGHT_VERIFIED")
