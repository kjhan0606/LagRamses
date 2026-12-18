"""Rank initial gas convergence and contrast at the fixed zoom translations."""
import sys
from pathlib import Path
import json
import numpy as np
from scipy.stats import spearmanr
from g434_initial_velocity import velocity
from g434_matched_density import grafic_density
from g434_matched_thermal import refmap
from ramses_snapshot_units import M_PER_KPC

q,l,source=map(Path,sys.argv[1:])
mask,reg=refmap(q/"ic_refmap")
mask=mask.astype(bool)
other,r=refmap(l/"ic_refmap")
np.testing.assert_array_equal(mask,other)
np.testing.assert_array_equal(reg,r)
pos=np.argwhere(mask)
assert len(pos)==15116
table=np.loadtxt(source)
offsets=np.indices((8,)*3).reshape(3,-1).T*32
np.testing.assert_array_equal(table[:,:3],offsets)
growth=table[:,-1]
np.testing.assert_allclose(growth,table[:,5]/table[:,4]-1,rtol=0,atol=2e-15)
def scan(root):
    d,h=grafic_density(root/"ic_deltab")
    # Divide peculiar velocity by the physical cell size to obtain Myr^-1.
    factor=(365.25*86400*1e6)/(h["aexp"]*h["cell_mpc"]*M_PER_KPC)
    div=np.zeros_like(d)
    net=np.zeros_like(d)
    inward=0.
    for i,axis in enumerate('xyz'):
        v=velocity(root/("ic_velb"+axis),reg,h).astype(float)
        j=v*(1+d)
        for sign in (-1,1):
            div-=.5*factor*sign*np.roll(v,-sign,i)
            adj=np.roll(j,-sign,i)
            net-=.5*factor*sign*adj
            boundary=mask&~np.roll(mask,-sign,i)
            inward-=.5*factor*sign*(j[boundary]+adj[boundary]).sum()
    np.testing.assert_allclose(inward,net[mask].sum(),rtol=1e-10,atol=1e-14)
    for f in (net,div):
        assert abs(f.sum())<1e-12*np.abs(f).sum()
    rows=[]
    for shift,overlap in zip(offsets,table[:,3]):
        ix=tuple(((pos+shift)%256).T)
        assert mask[ix].sum()==overlap
        rows.append((d[ix].mean(),div[ix].mean(),net[ix].sum()/(1+d[ix]).sum(),np.mean(net[ix]>0)))
    return np.array(rows)
out={}
arrays=[table[:,:4],growth[:,None]]
labels=['dx','dy','dz','overlap','Q_growth']
for label,root in (('Q',q),('LCDM',l)):
    result=scan(root)
    arrays.append(result)
    assert np.isfinite(result).all()
    out[label]={}
    for key,x in zip(('delta','minus_div_v_Myr_inverse','mass_rate_Myr_inverse','positive_rate_fraction'),result.T):
        labels.append(label+'_'+key)
        others=x[1:]
        out[label][key]=dict(registered=x[0],lower=int(sum(others<x[0])),higher=int(sum(others>x[0])),
            quantiles=np.quantile(others,[.05,.5,.95]).tolist(),
            spearman_vs_Q_growth_shifts=spearmanr(others,growth[1:]).statistic)
np.savetxt("translations.tsv",np.hstack(arrays),delimiter="\t",header="\t".join(labels))
print(json.dumps(out,indent=2,allow_nan=False))
