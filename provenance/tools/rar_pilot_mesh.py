"""Resolve the signed paired bend into six terms on the original pilot radii."""
import csv
import json
from pathlib import Path
import numpy as np
from ngc2403_external_halo import dm_v2
from ngc2403_cpu512_radial_holdout import M_PER_KPC

def read(path):
    return json.loads(Path(path).read_text())


def terms(r, vb2, vq2, dark, pair):
    rr = pair["inner_kpc"]+pair["outer_kpc"]
    j = np.searchsorted(r,rr)
    np.testing.assert_array_equal(r[j],rr)
    w = np.array(pair.get("observation",pair)["weights"])
    for x in (w[:3],w[3:]):
        np.testing.assert_allclose(x.sum(),0,atol=1e-14)
    if np.any(vb2<=0) or np.any(vq2<=0) or np.any(dark<=0):
        raise ValueError("Nonpositive circular acceleration")
    # R cancels only in the model ratio. Check each projected model too.
    q = np.log10(vq2[j]/r[j])*w
    n = np.log10((vb2+dark)[:,j]/r[j])*w
    np.testing.assert_allclose(q.sum(),pair["qumond_dex"],atol=2e-13,rtol=0)
    np.testing.assert_allclose(n.sum(axis=1),pair["nfw_dex"],atol=2e-13,rtol=0)
    return q-n


def compare(label, pair, haloes, a,b,sigma):
    if a.shape!=b.shape or len(a)!=len(haloes) or not np.isfinite([a,b]).all():
        raise ValueError("Unmatched halo grid")
    delta=b-a
    old,new = a.sum(1),b.sum(1)
    changes = delta.sum(1)
    budget = abs(delta).sum(1)
    for k,halo in enumerate(haloes):
        table.append([label,*halo,old[k],new[k],new[k]/sigma,*delta[k],changes[k],budget[k]])
    nominal = [i for i,h in enumerate(haloes) if h[1:]==[0,0]]
    return dict(label=label,radii_kpc=pair["inner_kpc"]+pair["outer_kpc"],
                sigma_diagonal_dex=sigma,count=len(a),sign_flips=int(np.count_nonzero(old*new<0)),
                fine_gap_range_dex=[float(new.min()),float(new.max())],
                max_abs_shift_dex=float(max(abs(changes))),max_sum_abs_ring_shifts_dex=float(budget.max()),
                nominal=[dict(anchor=haloes[k][0],gap_dex=new[k],gap_over_sigma=new[k]/sigma,
                              inner_shift_dex=delta[k,:3].sum(),outer_shift_dex=delta[k,3:].sum(),
                              shift_dex=changes[k],sum_abs_ring_shifts_dex=budget[k]) for k in nominal])


table=[]
results=[]
halo = np.genfromtxt("halo.csv",delimiter=",",names=True)
halo = halo[halo["distance_mpc"]==3.16]
halo.sort(order=["stellar_offset_dex","c_offset_dex"])
for ml in (.5,.7):
    data=read(f"mesh_{ml}.json")
    p=data["bends"]
    names=[["FR02",h["stellar_offset_dex"],h["c_offset_dex"]] for h in halo]
    if [n[1:] for n in names]!=p["halo_offsets_dex"] or data["box_kpc"]!=256:
        raise ValueError("NGC halo order or box mismatch")
    arrays=[]
    for k,g in enumerate(data["grids"]):
        r=np.array(g["spherical_radii_kpc"])
        if g["cell_kpc"]!=.125/2**k:
            raise ValueError("Wrong grid order")
        dark=np.stack([dm_v2(r,h["dmo_m200c_msun"],h["r200c_kpc"],h["concentration"]) for h in halo])
        fields=[np.array(g[f+"_midplane_m_s2"])*r*M_PER_KPC/1e6 for f in ("newtonian","qumond")]
        arrays.append(terms(r,*fields,dark,dict(p,qumond_dex=p["qumond_dex"][k],nfw_dex=p["nfw_dex"][k])))
    results.append(compare(f"NGC2403_ml{ml}_125to62.5",p,names,*arrays,data["sigma_dex"]))

d=read("bends.json")
r=np.array(d["radii_kpc"])
anchors=read("halo.json")["observations"]["SPARC"]["anchors"]
names=[[key,h["stellar_offset_dex"],h["concentration_offset_dex"]] for key in anchors for h in anchors[key]]
if names!=d["halo_order"]:
    raise ValueError("DDO halo order mismatch")
dark=np.stack([dm_v2(r,h["dmo_m200c_msun"],h["r200c_kpc"],h["c200c"]) for key in anchors for h in anchors[key]])
key=lambda g:(g["height_kpc"],g["box_kpc"],g["mesh"])
raw={key(g):g for g in read("ring_fields.json")}
pairs,=[s["common_pairs"] for s in d["common"] if s["tolerance_dex"]==.05]
if len(pairs)!=2:
    raise ValueError("Unexpected shared selection")
for i,p in enumerate(pairs):
    arrays={}
    for s in d["settings"]:
        scan,=[x for x in s["bends"]["scan"] if x["tolerance_dex"]==.05]
        row,=[x for x in scan["pairs"] if all(x[t]==p[t] for t in ("stride","inner_kpc","outer_kpc"))]
        if arrays and obs!=row["observation"]:
            raise ValueError("Changed observation")
        obs=row["observation"]
        g=raw[key(s)]
        np.testing.assert_array_equal(r,g["radii_kpc"])
        arrays[key(s)] = terms(r,np.array(g["baryon_kms"])**2,np.array(g["qumond_kms"])**2,dark,row)
    for h in (.2,.65):
        for tag,u,v in (("250to125",(64,256),(64,512)),("125to62.5",(64,512),(64,1024)),
                        ("box64to128_at125",(64,512),(128,1024))):
            results.append(compare(f"DDO154_pair{i+1}_h{h}_{tag}",p,names,arrays[(h,)+u],arrays[(h,)+v],obs["linear_diagonal_dex"]))
with open("terms.csv","x") as f:
    out=csv.writer(f,lineterminator="\n")
    out.writerow(["case","anchor","stellar_offset","c_offset","old_gap","new_gap","new_gap_over_sigma",
                  *[f"shift_{k+1}" for k in range(6)],"net_shift","sum_abs_shifts"])
    out.writerows(table)
print(json.dumps(results,indent=2,allow_nan=False))
