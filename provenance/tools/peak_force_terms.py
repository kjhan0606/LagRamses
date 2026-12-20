"""Attribute the signed inward peculiar acceleration difference at fixed coordinates."""
import csv
from itertools import permutations
import json
from pathlib import Path
import sys
import numpy as np

from peak_z9_flow import read_rows
from peak_z9_gravity import N, EPOCH, fields, sphere, internal

UNITS = 1.e12
FACTORS = ["gas","gravity","weight"]


def project(m, dx, force):
    w = m/m.sum(axis=1,keepdims=True)
    rel = dx[None]-(w@dx)[:,None,:]
    width = np.sqrt(np.einsum("bi,bij,bij->b",w,rel,rel))
    # Centring the coordinates makes a spatially constant acceleration drop out.
    return -np.einsum("bi,bij,bij->b",w,rel,force)/width


def split(c):
    # Binary indices 1 (Q gas source), 2 (QUMOND), 4 (Q mass weights).
    paths = []
    for order in permutations(range(3)):
        k = 0
        terms = np.zeros((len(c),3))
        for f in order:
            j = k + 2**f
            terms[:,f] = c[:,j]-c[:,k]
            k = j
        np.testing.assert_allclose(terms.sum(1),c[:,7]-c[:,0],atol=1.e-11,rtol=1.e-12)
        paths.append(terms)
    phi = np.mean(paths,axis=0)
    for i,b in enumerate((1,2,4)):
        closed = sum((c[:,k+b]-c[:,k])*(2 if k in (0,7-b) else 1)/6 for k in range(8) if not k&b)
        np.testing.assert_allclose(phi[:,i],closed,atol=1.e-11,rtol=1.e-12)
    return phi,np.stack(paths)


def controls():
    b = np.arange(8)[:,None]//np.array([1,2,4])%2
    t = b@[1.,-2.,3.]+6*b[:,0]*b[:,1]+12*b.prod(1)
    np.testing.assert_allclose(split(t[None])[0],[[8.,5.,7.]])
    dx = sphere(2).astype(float)
    m = np.arange(1,len(dx)+1,dtype=float)
    test = -1.5*dx+np.cross(dx,[1.,2.,3.])+[20.,4.,-8.]
    np.testing.assert_allclose(project(m[None],dx,test[None]),internal(m,dx,test)["inward"],atol=1.e-12)


def samples(old):
    rows = read_rows("catalog.tsv")
    listed = []
    for tag,group,n in (("random","random",8192),("q","q_initial",54),("l","l_initial",13610)):
        parts = sorted((t for t in rows if t["sample_signs"].startswith(tag+"_")),key=lambda t:int(t["source_index"]))
        assert len(parts)==n
        for t in parts:
            listed.append((group,t["source_index"],*[int(t["i"+k]) for k in "xyz"]))
    assert len(listed)==len(rows)
    for i in range(1,57):
        listed.append(("q_late",str(i),*old["sites"][str(i)]["xyz"]))
    for p in read_rows("pilot.tsv"):
        xyz = [int(p["i"+k]) for k in "xyz"]
        assert old["sites"][p["sample_signs"]]["xyz"]==xyz
        listed.append(("pilot",p["sample_signs"],*xyz))
    assert len(listed)==21918
    with open("positions.tsv","x") as f:
        w = csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["group","label","x","y","z"])
        w.writerows(listed)
    return np.array([p[0] for p in listed]),np.array([p[1] for p in listed]),np.array([p[2:] for p in listed])


def measure(density,force,sites,r):
    dx = sphere(r)
    states = []
    for j in range(0,len(sites),128):
        ix = tuple(((sites[j:j+128,None,:]+dx)%N).transpose(2,0,1))
        masses = [m[ix] for m in density]
        nl,ql,nq,qq,ll = [f[(slice(None),)+ix].transpose(1,2,0)*UNITS for f in force]
        dm = ll-nl
        # Keep the simultaneous LCDM dark field fixed when exchanging the gas.
        combo = [ll,nq+dm,ql,qq]
        y = [project(m,dx,g) for m in masses for g in combo]
        y += [project(np.ones_like(masses[0]),dx,g) for g in (nl,nq,ll,nq+dm,ql,qq)]
        y += [project(m,dx,g) for m,g in zip(masses,(nl,nq))]
        states.append(np.column_stack(y))
    values = np.concatenate(states)
    assert np.isfinite(values).all()
    return values


def rms(x):
    return np.sqrt(np.mean(x*x,axis=0))


def describe(s,r,group,match):
    row = dict(group=group,radius=r,matched=int(match),n=len(s))
    if not len(s):
        return row
    delta = s[:,7]-s[:,0]
    phi,paths = split(s[:,:8])
    p = delta@phi/(delta@delta)
    np.testing.assert_allclose(sum(p),1.,atol=1.e-10)
    # Differences with both the source and mass weights held fixed.
    l_fixed = s[:,2]-s[:,0]
    q_fixed = s[:,7]-s[:,5]
    row.update(mean=delta.mean(),rms=rms(delta),positive=int(sum(delta>0)),
               inward_l=int(sum(s[:,0]>0)),inward_q=int(sum(s[:,7]>0)),
               fixed_l_rms=rms(l_fixed),fixed_q_rms=rms(q_fixed),
               fixed_opposite=int(sum(l_fixed*q_fixed<0)),
               volume_rms=rms(s[:,13]-s[:,10]),
               cancellation=np.mean(abs(phi).sum(1)-abs(delta)))
    projection = np.einsum("i,pij->pj",delta,paths)/(delta@delta)
    for k,name in enumerate(FACTORS):
        row[name+"_mean"] = phi[:,k].mean()
        row[name+"_rms"] = rms(phi[:,k])
        row[name+"_projection"] = p[k]
        row[name+"_low"] = min(projection[:,k])
        row[name+"_high"] = max(projection[:,k])
    return row


def save(name,rows):
    with open(name+".csv","x") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


controls()
old = json.loads(Path("prior.json").read_text())
mode, = sys.argv[1:]
epoch = {"early":.02000715729523397,"late":EPOCH}[mode]
assert abs(old["epoch"]-epoch)<1.e-13
groups,labels,points = samples(old)
dl,l,ml = fields("l",epoch)
dq,q,mq = fields("q",epoch)
np.testing.assert_allclose(ml["scale"],mq["scale"],rtol=1.e-8,atol=0)
for b in ("q","l"):
    record = json.loads(Path(b,"summary.json").read_text())
    np.testing.assert_allclose(record["saved"]["omega_m"]*record["saved"]["gas_mass_code"],
                               .0493017,rtol=3.e-6,atol=0)
forces = [l["gas"],l["qumond"],q["gas"],q["qumond"],l["lcdm"]]
stats,examples,arrays = [],[],{}
largest = 0.
for j,r in enumerate((2,4)):
    values = measure((dl,dq),forces,points,r)
    arrays["r"+str(r)] = values
    for idx in np.flatnonzero(np.isin(groups,["pilot","q_late"])):
        case = old["sites"][labels[idx]]
        for col,k,field in ((7,"q","qumond"),(0,"l","lcdm"),(2,"l","qumond"),(14,"l","gas"),(15,"q","gas")):
            expected = case[k][j][field]["inward"]*UNITS
            largest = max(largest,abs(values[idx,col]-expected))
            np.testing.assert_allclose(values[idx,col],expected,atol=1.e-10,rtol=1.e-11)
        v = values[idx]
        attr,orders = split(v[None,:8])
        examples.append(dict(label=labels[idx],r=r,L=v[0],Q=v[7],gap=v[7]-v[0],
                             gas=attr[0,0],gravity=attr[0,1],weight=attr[0,2],on_L=v[2]-v[0],on_Q=v[7]-v[5]))
    good = (values[:,8]>0)&(values[:,9]>0)
    good[good] = abs(np.log10(values[good,8]/values[good,9]))<=.03
    arrays["match"+str(r)] = good
    for g in ("random","q_initial","l_initial","q_late"):
        for match in (False,True):
            mask = groups==g
            if match:
                mask &= good
            stats.append(describe(values[mask],r,g,match))
save("groups",stats)
save("examples",examples)
np.savez_compressed("states.npz",**arrays)
print(json.dumps(dict(mode=mode,epoch=epoch,positions=len(points),units="1e-12 m/s^2",
                      columns=["LLL","QLL","LQL","QQL","LLQ","QLQ","LQQ","QQQ",
                               "NLV","NQV","LLV","QLV","LQV","QQV","NLL","NQQ"],
                      q=mq,l=ml,comparisons=len(examples)*5,max_difference=largest),indent=2,allow_nan=False))
