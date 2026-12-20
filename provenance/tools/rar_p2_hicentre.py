"""Compare inner velocity continuations at fixed J124531 mass support, geometry and beams."""
import sys
import json
from pathlib import Path
import numpy as np

sys.path.insert(0,".")
from fixed import read,write,G,KPC,ARCSEC,nfw
import annular
from beam import operators
from bank import ins,templates,counterfactual

def meta(f):
    return json.loads(Path(f+".json").read_text())

def load(f):
    return np.load(f+".npz",allow_pickle=False)

i = 5
prior = "constant_sfr_broad"
row, = [x for x in read("selection") if int(x["index"])==i and x["prior"]==prior]
name = row["name"]
assert "J124531" in name
key = f"{i}_{prior}"
old,ops,draw,force = map(load,("halo","operator","DR1-draws","force"))
raw = old[key+"_raw"]
r0,radius,view,intensity,slope,adj,dv = [ops[k+"5"] for k in
    ("radial","radius","view","intensity","slope","adj","dv")]
annular.diagnostics = []
aa = annular.conditional(row,i,adj,intensity,r0,view).reshape(3,*adj.shape)
bb = operators(row,ops,[]).reshape(3,*adj.shape)
A = np.concatenate((aa[[0,2]],bb[[2]],aa[[1]],bb[[1]]),axis=0).reshape(-1,len(view))
prefix = f"candidate{meta('DR1-contract')['candidate_order'].index(name)}_{prior}_"
d,h,c = [draw[prefix+k][raw] for k in ("distance_mpc","halo_mass_msun","concentration")]
star, = [float(r["enclosed_stellar_mass_per_DA_Mpc2"]) for r in read("stellar")
         if r["template_lines"]=="1" and r["prior"]==prior and r["name"]==name]
b,q = [np.interp(r0,np.r_[0.,force["radius"]],np.r_[0.,a])*KPC/1.e6 for a in force[key+"_fine"]]
halos = ("m11i","m11e")
profiles = [load(f) for f in halos]
joint = np.logical_and.reduce([abs(np.log10(d*d*star/meta(f)["Mstar90"]))<=.3 for f in halos])
eligible = np.flatnonzero(joint & (d*radius.max()*1.e3/ARCSEC<=20.) & (d*radius.min()*1.e3/ARCSEC>=.01))
strict = np.intersect1d(*[old[key+"_"+f+"_ix"] for f in halos])
assert np.isin(strict,eligible).all()
half, = {float(r["half_width"]) for r in read("contributions") if r["name"]==name and r["policy"]=="cover"}
_,grid,tables = templates(float(dv),half)
rng = np.random.default_rng(20261220)
sigmas = rng.choice(ins.SIGMAS,4096)[raw]
offsets = rng.normal(0.,5.,4096)[raw]
C = old[key+"_C"]
save = dict(raw=raw,C=C,strict=strict,eligible=eligible,sigma=sigmas,distance=d)
table_rows = []
def spectra(speeds,t):
    v = speeds*view+offsets[t]
    s = sigmas[t]
    assert abs(v).max()+6*s+2*dv<=half
    j = np.floor((v-grid[0])/.125).astype(int)
    assert j.min()>=0 and j.max()+1<len(grid)
    z = tables[s][j]+(tables[s][j+1]-tables[s][j])*((v-grid[j])/.125)[...,None]
    return (A@z).reshape(len(speeds),5,len(C))

for pc in (100,200):
    records,ids,affected,anchors = [],[],[],[]
    for t in eligible:
        r = d[t]*radius*1.e3/ARCSEC
        keep = r>=pc/1000.
        first = np.argmin(np.where(keep,r,np.inf))
        assert keep.any() and not keep.all()
        v2 = [r*q,r*b+nfw(h[t:t+1],c[t:t+1],r[None])[0]]
        v2 += [r*b+G*np.interp(r,z["radius"],z["dm_mass"])/r for z in profiles]
        corrected = np.stack(v2)+sigmas[t]**2*slope
        assert (corrected.min()>0)==bool(t in strict)
        if corrected[:,keep].min()<=0:
            continue
        # Build the smooth ratio outside the aperture first. Give every
        # physical and smooth curve the same continuation rule down to R=0.
        outer = np.sqrt(corrected[:,keep])
        controls = [counterfactual(outer[[0,j]],intensity[keep],r0[keep])[1] for j in (1,2,3)]
        v = np.empty((10,len(view)))
        v[:,keep] = np.vstack([outer,*controls])
        v[:,~keep] = v[:,first,None]*(r[~keep]/r[first])
        np.testing.assert_allclose(v[:,~keep]/r[~keep],np.broadcast_to(v[:,first,None]/r[first],v[:,~keep].shape))
        records.append(spectra(v,t))
        ids.append(t)
        affected.append(intensity[~keep].sum()/intensity.sum())
        anchors.append(r[first])
    ids = np.array(ids)
    assert np.isin(strict,ids).all()
    print(pc,len(eligible),len(strict),len(ids),flush=True)
    save[str(pc)+"_ids"] = ids
    save[str(pc)] = np.stack(records)
    for s in ins.SIGMAS:
        table_rows.append(dict(pc=pc,sigma=s,proposed=sum(sigmas[eligible]==s),strict=sum(sigmas[strict]==s),
            passed=sum(sigmas[ids]==s),median_flux_inside=np.median(affected),max_flux_inside=max(affected),
            median_anchor_kpc=np.median(anchors),max_anchor_kpc=max(anchors)))
write("counts",table_rows)
np.savez_compressed("centre.npz",**save)
print("CENTRE_LIGHT_VERIFIED")
