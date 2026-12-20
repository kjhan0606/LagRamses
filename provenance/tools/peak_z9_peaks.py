"""Search for physically contracting gas on the two registered parent scales."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import convolve, maximum_filter
from scipy.spatial import cKDTree

from peak_z9_flow import N, controls, moment, read_mesh, read_rows, sample

EPOCH = 0.10003091600664463
SHIFTS = np.concatenate((np.eye(3,dtype=int),-np.eye(3,dtype=int)))


def sphere(radius):
    dx = np.indices((2*radius+1,)*3).reshape(3,-1).T-radius
    return dx[(dx*dx).sum(axis=1)<=radius**2]


def locate(density):
    """Use only the enclosed gas density. No velocities enter the selection."""
    kernel = np.zeros((5,)*3)
    kernel[tuple((sphere(2)+2).T)] = 1./33
    rho = convolve(density,kernel,mode="wrap")
    centres = np.argwhere((rho>1) & (rho==maximum_filter(rho,size=9,mode="wrap")))
    value = rho[tuple(centres.T)]
    # Stable ranking, with lexicographic order for exact ties.
    order = np.argsort(-value,kind="stable")
    centres, value = centres[order], value[order]
    if len(centres)>1:
        tree = cKDTree(centres,boxsize=density.shape)
        keep = np.ones(len(centres),bool)
        for i,j in sorted(tree.query_pairs(4,p=np.inf)):
            assert value[i]==value[j]
            if keep[i]:
                keep[j] = False
        centres, value = centres[keep],value[keep]
    assert len(centres)
    return centres,value


def rates(m,v,r,h):
    """Principal rates of the best mass-weighted affine physical flow in units H."""
    w = m/m.sum(axis=1,keepdims=True)
    x = r[None]-(w@r)[:,None,:]
    u = v-np.einsum("bi,bij->bj",w,v)[:,None,:]
    cross = x.transpose(0,2,1)*w[:,None,:]
    gradient = np.linalg.solve(cross@x,cross@u)/h
    strain = np.eye(3)+.5*(gradient+gradient.transpose(0,2,1))
    return np.linalg.eigvalsh(strain)


def test():
    controls()
    r = sphere(2).astype(float)
    h = 13.
    m = np.linspace(.1,4.,len(r))[None,:]
    # A shear can decrease the rms radius while one axis expands.
    for k in ([1.2,1.2,1.2],[2.5,2.,-.5],[0.,0.,0.]):
        v = (np.cross([7.,2.,3.],r)-r*h*k+[2.,3.,4.])[None]
        np.testing.assert_allclose(rates(m,v,r,h)[0],np.sort(1-np.array(k)),atol=1.e-13)
        if k[0]==2.5:
            assert moment(m,v,r,h)[0]>1 and rates(m,v,r,h)[0,-1]>0
    block = np.ones((24,)*3)
    for origin in ([0,23,1],[10,10,10]):
        block[tuple(((origin+sphere(2))%24).T)] += 3
    c,d = locate(block)
    np.testing.assert_allclose(d,4.)
    assert sorted(c.tolist())==[[0,23,1],[10,10,10]]


def measure(cube,meta,pos,radius):
    dx = sphere(radius)
    h = meta["hubble_kms_mpc"]
    r = dx*meta["proper_cell_mpc"]
    parts = []
    for j in range(0,len(pos),128):
        centres = pos[j:j+128]
        ijk = (centres[:,None,:]+dx)%N
        g = cube[tuple(ijk.transpose(2,0,1))]
        m,v = g[...,0],g[...,1:4]
        c = moment(m,v,r,h)
        # Compare the first position in each batch to the pairwise identity.
        a,b = np.triu_indices(len(dx),1)
        dr = r[a]-r[b]
        du = v[0,a]-v[0,b]
        w = m[0,a]*m[0,b]
        direct = -np.sum(w*np.sum(dr*du,axis=1))/(h*np.sum(w*np.sum(dr*dr,axis=1)))
        np.testing.assert_allclose(direct,c[0],atol=1.e-11,rtol=1.e-10)
        eig = rates(m,v,r,h)
        excised = m.copy()
        excised[np.arange(len(m)),m.argmax(axis=1)] = 0
        cut = moment(excised,v,r,h)
        shifts = (centres[:,None,:]+SHIFTS)%N
        moved = sample(cube,meta,shifts.reshape(-1,3),radius)[:,1].reshape(-1,6)
        parts.append(np.column_stack((m.mean(1),c,eig,cut,moved.min(1),m.max(1)/m.sum(1))))
    y = np.concatenate(parts)
    assert y.shape==(len(pos),8) and np.isfinite(y).all()
    return y


def masks(table):
    small,large = table
    core = (small[:,0]>1)&(small[:,0]>large[:,0])
    inward = (small[:,1]>1)&(large[:,1]>1)
    stable = inward & np.logical_and.reduce([a[:,j]>1 for a in table for j in (5,6)])
    axes = (small[:,4]<0)&(large[:,4]<0)
    return dict(overdense_core=core,contracting_small=small[:,1]>1,contracting_large=large[:,1]>1,
                contracting_both=inward,core_and_contracting=core&inward,
                stable_core=core&stable,three_axes=axes,stable_core_three_axes=core&stable&axes)


def row(table,i):
    return [dict(rho_over_mean=a[i,0],C=a[i,1],principal_rates_over_H=a[i,2:5].tolist(),
                 C_excised=a[i,5],min_C_shifted=a[i,6],largest_mass_fraction=a[i,7]) for a in table]


def run(mode):
    assert mode in ("q","pair","fine")
    roots = {"q":["q"],"pair":["q","l"],"fine":["q","fine"]}[mode]
    store, centres, peak, models = {}, {}, {}, {}
    pilots = read_rows("pilot.tsv")
    locations = np.array([[int(p["i"+k]) for k in "xyz"] for p in pilots])
    labels = [p["sample_signs"] for p in pilots]
    assert len(set(labels))==6
    old = json.loads(Path("prior.json").read_text())
    for key in roots:
        data,meta = read_mesh(key,EPOCH)
        store[key] = data
        centres[key],peak[key] = locate(data[...,0])
        top = np.unravel_index(data[...,0].argmax(),(N,)*3)
        models[key] = dict(**meta,highest_cell=[int(i) for i in top],rho_over_mean=data[top][0])
    results = dict(mode=mode,models=models,selection={},fixed={},highest_cell={})
    arrays = {}
    for key in roots:
        for label,pts in (("fixed",locations),("highest_cell",np.array([models[key]["highest_cell"]]))):
            t = [measure(store[key],models[key],pts,r) for r in (2,4)]
            if label=="fixed":
                results[label][key] = {name:row(t,i) for i,name in enumerate(labels)}
                if key=="q":
                    for r,a in zip((2,4),t,strict=True):
                        ref = old["radii"][str(r)]["q"]["pilots"]
                        np.testing.assert_allclose(a[:,:2],[[1+ref[n]["delta"],ref[n]["contraction"]]
                                                           for n in labels],atol=1.e-12,rtol=1.e-10)
            else:
                results[label][key] = row(t,0)
    for src,pts in centres.items():
        arrays[src+"_xyz"] = pts
        report = results["selection"][src] = dict(count=len(pts),models={})
        flags,tables = {},{}
        for key in roots:
            t = np.stack([measure(store[key],models[key],pts,r) for r in (2,4)])
            if key==src:
                np.testing.assert_allclose(t[0,:,0],peak[src],rtol=1.e-12,atol=1.e-12)
            arrays[src+"_at_"+key] = tables[key] = t
            flags[key] = masks(t)
            report["models"][key] = {k:int(v.sum()) for k,v in flags[key].items()}
        common = {k:np.logical_and.reduce([f[k] for f in flags.values()]) for k in flags[src]}
        report["common"] = {k:int(v.sum()) for k,v in common.items()}
        def example(i):
            return dict(xyz=pts[i].tolist(),**{key:row(t,i) for key,t in tables.items()})
        report["densest"] = example(0)
        report["first_stable"] = [example(i) for i in np.flatnonzero(common["stable_core_three_axes"])[:3]]
        if len(roots)>1:
            other, = set(roots)-{src}
            diff = tables[other][:,:,1]-tables[src][:,:,1]
            report["rms_difference_C"] = np.sqrt(np.mean(diff**2,axis=1)).tolist()
            report["changed_contraction_class"] = int(np.sum(flags[src]["contracting_both"]!=flags[other]["contracting_both"]))
    np.savez_compressed("catalogue.npz",**arrays)
    print(json.dumps(results,indent=2,allow_nan=False))


if __name__=="__main__":
    test()
    run(sys.argv[1])
