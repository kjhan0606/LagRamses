"""Cyclic correlation of the initial gas fields with the registered window."""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.fft import rfftn,irfftn,set_workers
from g434_initial_velocity import velocity
from g434_matched_density import grafic_density
from g434_matched_thermal import refmap
from ramses_snapshot_units import M_PER_KPC

q,l,source=map(Path,sys.argv[1:])
table=np.loadtxt(source)
index=tuple(table[:,:3].astype(int).T)
mask,reg=refmap(q/"ic_refmap")
other,reg2=refmap(l/"ic_refmap")
np.testing.assert_array_equal(mask,other)
np.testing.assert_array_equal(reg,reg2)
assert mask.sum()==15116
def stats(x):
    v=x[0,0,0]
    assert np.isfinite(x).all()
    return dict(value=v,lower=int(np.sum(x<v)),higher=int(np.sum(x>v)),rms=np.sqrt(np.mean(x*x)))
with set_workers(2):
    n=mask.shape[0]
    assert n==256
    window=np.conj(rfftn(mask.astype(float)))/mask.sum()
    k=np.rint(n*np.fft.fftfreq(n)).astype(int)
    k2=k[:,None,None]**2+k[None,:,None]**2+np.arange(n//2+1)**2
    report=dict(count=n**3)
    for name,root,col in [('Q',q,5),('LCDM',l,9)]:
        d,h=grafic_density(root/"ic_deltab")
        rate=np.zeros_like(d)
        factor=(365.25*86400*1e6)/(h["aexp"]*h["cell_mpc"]*M_PER_KPC)
        for i,s in enumerate("xyz"):
            j=(1+d)*velocity(root/("ic_velb"+s),reg,h)
            rate+=.5*factor*(np.roll(j,1,i)-np.roll(j,-1,i))
        density_modes=rfftn(d)*window
        delta=irfftn(density_modes)
        net=irfftn(rfftn(rate)*window)/(1+delta)
        np.testing.assert_allclose(delta[index],table[:,col],rtol=1e-10,atol=1e-15)
        np.testing.assert_allclose(net[index],table[:,col+2],rtol=1e-10,atol=1e-15)
        assert delta.min()>-1
        report[name]=dict(delta=stats(delta),mass_rate_Myr_inverse=stats(net),
                          both_negative=int(((net<0)&(delta<0)).sum()),mass_rate_positive=int((net>0).sum()))
        cuts={}
        for limit in (1,2,4,8,16):
            low=irfftn(np.where(k2<=limit**2,density_modes,0))
            high=delta-low
            np.testing.assert_allclose(np.mean(delta**2),np.mean(low**2)+np.mean(high**2),rtol=1e-12,atol=0)
            cuts[limit]=dict(low=stats(low),high=stats(high))
        report[name]["density_split"]=cuts
        if name=="Q":
            qdelta,qrate=delta,net
    report["opposite_rate_signs"]=int(((net*qrate)<0).sum())
    report["opposite_density_signs"]=int(((delta*qdelta)<0).sum())
    report["Q_negative_LCDM_positive"]=int(((qrate<0)&(net>0)).sum())
print(json.dumps(report,indent=2,allow_nan=False))
