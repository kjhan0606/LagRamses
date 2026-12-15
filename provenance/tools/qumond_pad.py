"""Hold density and sink kernel fixed while varying AMR padding."""
import json
from pathlib import Path
import numpy as np
from qumond_peak import refine, topology, solver, owner

def trial(j, ref, *, layouts=None, anchor=None):
    with open(f"composite_epoch_{j:05d}_leaf.tsv") as stream:
        coeff,a0,*ext=map(float,next(stream).split()[2:])
        assert not any(ext)
        c=np.loadtxt(stream)
    with open(f"sinks_epoch_{j:05d}.tsv") as stream:
        width=float(next(stream).split()[2])
        center=np.loadtxt(stream)[4:7]
    assert width==.125 and np.all(np.abs(center-.5)<.1)
    direct=np.array(ref[str(j)]["direct"])
    norm=np.linalg.norm
    ids=owner(c,32)
    out=[]
    # L5 widths 2, 4 and 6 include the full kernel. The extra half cell
    # in refine() keeps the kernel away from a patch face even at birth.
    if layouts is None:
        layouts=((),(2,),(4,),(6,),(6,2),(6,3),(6,4),(6,4,2))
    for layers in layouts:
        f=refine(c,layers,pos=center if anchor is None else anchor)
        x=f[:,2:5]
        idx=ids[tuple((x*32).astype(int).T)]
        np.testing.assert_array_equal(f[:,6],c[idx,6])
        np.testing.assert_array_equal(np.bincount(idx,weights=f[:,5]**3),c[:,5]**3)
        half=f[:,5,None]/2
        w=np.maximum(0,np.minimum(x+half,center+width/2)-
                     np.maximum(x-half,center-width/2)).prod(1)/width**3
        np.testing.assert_allclose(w.sum(),1,rtol=0,atol=2e-13)
        l,r,_,_=topology(f)
        changed=f[l,1]!=f[r,1]
        edge=np.unique(np.r_[l[changed],r[changed]])
        if layers:
            assert min(f[w>0,1])==4+len(layers)
        # Sparse LU fixes the constant mode explicitly. The projected
        # BiCGSTAB iteration broke down on the nested hierarchy in 1755460.
        fields,res=solver(f,coeff,a0)(f[:,6])
        acceleration=w@fields[1]
        if not layers:
            np.testing.assert_allclose(acceleration,ref[str(j)]["amr"],rtol=1e-6,atol=1e-14)
        out.append(dict(layers=layers,leaves=len(f),edge_weight=w[edge].sum(),
                        residual=res,acceleration=acceleration.tolist(),
                        relative=norm(acceleration-direct)/norm(direct)))
    return out


if __name__=="__main__":
    ref=json.loads(Path('edges.json').read_text())
    print(json.dumps({j:trial(j,ref) for j in (6,11,16)},indent=2,allow_nan=False))
