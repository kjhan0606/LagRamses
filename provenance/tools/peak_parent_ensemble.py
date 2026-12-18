"""Common-phase z99 large-scale environment pilot. No dynamical ICs are written."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import irfftn, rfftn
from scipy.ndimage import maximum_filter

from qumond_parent_spectra import spline

N = 256
R = 8.0
SEEDS = range(8)


def filters(length, tables):
    # Integer squared radii allow one transfer evaluation per distinct shell.
    f = np.rint(np.fft.fftfreq(N)*N).astype(np.int32)
    r2 = f[:,None,None]**2+f[None,:,None]**2+np.arange(N//2+1,dtype=np.int32)[None,None,:]**2
    k = np.sqrt(np.arange(1,3*(N//2)**2+1))*2*np.pi/length
    base = k**(.965/2)*np.exp(-.5*(R*k)**2)
    kernels = {}
    for name, table, col in (("q",tables[0],2),("gas",tables[1],2),("matter",tables[1],6)):
        kernel = np.r_[0.,base*spline(table,col,k)][r2]
        kernel[N//2,:,:] = kernel[:,N//2,:] = kernel[:,:,N//2] = 0
        kernels[name] = kernel
    weights = np.ones(N//2+1)*2
    weights[[0,-1]] = 1
    def dot(a,b):
        return float(np.einsum("ijk,ijk,k->",a,b,weights))
    for kernel in kernels.values():
        kernel *= np.sqrt(N**3/dot(kernel,kernel))
    return kernels, {name:dot(kernels["q"],kernels[name])/N**3 for name in ("gas","matter")}


def sample(length, seed, kernels):
    rng = np.random.default_rng([20261218,length,seed])
    phases = rfftn(rng.standard_normal((N,)*3),workers=2)
    fields = {key:irfftn(phases*kernel,workers=2) for key,kernel in kernels.items()}
    q = fields["q"]
    target = np.unravel_index(q.argmax(),q.shape)
    peaks = (maximum_filter(q,3,mode="wrap")==q) & (q>=2)
    result = dict(seed=seed, q_max=float(q[target]), target=list(map(int,target)), q_peaks_ge2=int(peaks.sum()))
    for name in ("gas","matter"):
        field = fields[name]
        other = (maximum_filter(field,3,mode="wrap")==field) & (field>=2)
        result[name] = dict(at_q_max=float(field[target]), q_peaks_positive=int((field[peaks]>0).sum()),
                            q_peaks_ge2_both=int((field[peaks]>=2).sum()), other_peaks_ge2=int(other.sum()),
                            q_at_other_max=float(q.ravel()[field.argmax()]),
                            realized_correlation=float(np.mean(q*field)/q.std()/field.std()))
    return result


if __name__=="__main__":
    tables = [np.loadtxt(Path(p)/"transfer_z99.dat") for p in sys.argv[1:]]
    report = dict(grid=N, smoothing_mpc_h=R, cases={})
    for length in (800,1600):
        kernels, theory = filters(length,tables)
        rows = [sample(length,i,kernels) for i in SEEDS]
        totals = {}
        for name in ("gas","matter"):
            totals[name] = dict(positive_at_q_max=sum(r[name]["at_q_max"]>0 for r in rows),
                                ge2_at_q_max=sum(r[name]["at_q_max"]>=2 for r in rows),
                                q_peaks=sum(r["q_peaks_ge2"] for r in rows),
                                q_peaks_positive=sum(r[name]["q_peaks_positive"] for r in rows),
                                q_peaks_ge2_both=sum(r[name]["q_peaks_ge2_both"] for r in rows))
        print(length,theory,totals,file=sys.stderr,flush=True)
        report["cases"][length] = dict(theory=theory,totals=totals,rows=rows)
        del kernels
    print(json.dumps(report,indent=2,allow_nan=False))
