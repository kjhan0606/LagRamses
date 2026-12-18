"""Test a signed radial response by excluding the target Fourier pair from each fit."""
import csv
import numpy as np
from scipy.fft import rfftn,irfftn
from peak_uniform_force import forces


def project(x,y,radius,weights,total):
    # All modes are strictly below Nyquist. Each member of a conjugate
    # pair contributes the same real product, including in the kz=0 plane.
    def other(z):
        return np.bincount(radius,weights=weights*z)[radius]-2*z
    denom = other(abs(x)**2)
    assert denom.min()>0
    pred = x*(other((y*x.conj()).real)/denom)
    loss = total(abs(pred-y)**2)/total(abs(y)**2)
    assert np.isfinite(loss).all()
    return 1-loss


def measure(samples,root,modes,weights,total,edges,modes_of,grafic_density):
    density,meta=grafic_density(root/"ic8/ic_deltab")
    a=.01
    mpc=3.08e24
    a0=1.2e-8*(a**2*mpc/(meta["h0"]*1e5))**2/(a*256*meta["cell_mpc"]*mpc)
    rhs=1.5*meta["omega_m"]*a*(density-density.mean())
    gn,gq,_,_=forces(rhs,a0)
    for g,baseline in ((gn,6.792188516996086e-8),(gq,6.229444571430048e-7)):
        np.testing.assert_allclose(np.sqrt(np.sum(g*g,axis=0).mean()),baseline,rtol=1e-6,atol=0)
    def compression(g):
        return modes_of(sum(np.roll(v,1,i)-np.roll(v,-1,i) for i,v in enumerate(g))*128)
    qforce=compression(gq)
    nforce=compression(gn)
    np.testing.assert_allclose(modes_of(density),samples["q"][0][0],rtol=1e-10,atol=1e-17)
    # A signed, scale-dependent response must reproduce a linear test exactly.
    x=samples["l"][0][0]
    coeff=np.where(modes%2,1.,-1.)*(1+modes/100.)
    np.testing.assert_allclose(project(x,coeff*x,modes,weights,total),1.,atol=1e-12,rtol=0)
    with open("projection.csv","x",newline="") as stream:
        w=csv.writer(stream,lineterminator="\n")
        w.writerow("model lo hi density compression newton_gas_force qumond_gas_force".split())
        for name,(start,end) in samples.items():
            y=end[0]-start[0]
            inputs=list(start)
            if name in ("q","qfine","n"):
                np.testing.assert_array_equal(start[0],samples["q"][0][0])
                inputs.extend((nforce,qforce))
            scores=[project(x,y,modes,weights,total) for x in inputs]
            for i,(lo,hi) in enumerate(zip(edges,edges[1:])):
                w.writerow([name,lo,hi,*[v[i] for v in scores],*([""]*(4-len(scores)))])

    # Filter only the input density. Evaluate all output modes of the nonlinear solve.
    k=np.rint(np.fft.fftfreq(256)*256).astype(int)
    ksq=k[:,None,None]**2+k[None,:,None]**2+np.arange(129)**2
    spec=rfftn(rhs)
    del gn,gq
    with open("filtered.csv","x",newline="") as stream:
        w=csv.writer(stream,lineterminator="\n")
        w.writerow("model cutoff lo hi long_score short_score full_score long_over_full short_over_full coupling_over_full".split())
        for cutoff in (4,8):
            long=irfftn(spec*((ksq>0)&(ksq<cutoff**2)))
            short=irfftn(spec*(ksq>=cutoff**2))
            np.testing.assert_allclose(long+short,rhs,atol=1e-18,rtol=1e-10)
            gl=compression(forces(long,a0)[1])
            gs=compression(forces(short,a0)[1])
            relative=[np.sqrt(total(abs(z)**2)/total(abs(qforce)**2)) for z in (gl,gs,qforce-gl-gs)]
            for name,(start,end) in samples.items():
                change=end[0]-start[0]
                scores=[project(z,change,modes,weights,total) for z in (gl,gs,qforce)]
                for i,(lo,hi) in enumerate(zip(edges,edges[1:])):
                    if lo>=cutoff:
                        w.writerow([name,cutoff,lo,hi,*[z[i] for z in scores+relative]])
