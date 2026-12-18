"""Finite-volume errors of the two z99 input spectra at fixed comoving smoothing."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.signal import fftconvolve

from qumond_parent_spectra import spline

LENGTHS = (25, 50, 100, 200, 300, 400, 500, 600, 800, 1000, 1200, 1600, 2400, 3200)
R = 25/256
FIELDS = {
    "density": (2, .965),
    "velocity": (11, -1.035),
    "relative_velocity": (11, -1.035),
    "newtonian_acceleration": (2, -1.035),
}


def shells(length):
    # Exact spherical integer shells at low k. Replace only the dense high-k tail
    # by an integral. Compare two matching points to track this approximation.
    n = max(192, int(np.ceil(2*length/(2*np.pi))))
    count = np.bincount(np.arange(-n,n+1)**2).astype(float)
    mult = np.rint(fftconvolve(fftconvolve(count,count),count))
    assert mult.min() == 0 and mult.sum() == (2*n+1)**3 and mult[1] == 6
    idx = np.flatnonzero(mult[:n*n+1])[1:]
    return 2*np.pi/length*np.sqrt(idx), mult[idx]


def power(table, field, k):
    col, index = FIELDS[field]
    window = np.exp(-(k*R)**2)
    if field == "relative_velocity":
        # Trace of the pairwise peculiar velocity structure function at 6 cells.
        window *= 2*(1-np.sinc(k*6*R/np.pi))
    return window*k**index*spline(table,col,k)**2


def integral(table, field, logk):
    k = np.exp(logk)
    p = power(table,field,k)
    volume = k**3/(2*np.pi**2)
    cumul = cumulative_trapezoid(p*volume,logk,initial=0)
    squared = cumulative_trapezoid(p*p*volume,logk,initial=0)
    return cumul,squared


def measure(table, field, grids):
    logk = np.linspace(np.log(1.1e-5), np.log(80.), 131073)
    cumul, squared = integral(table,field,logk)
    coarse, _ = integral(table,field,logk[::2])
    ref = cumul[-1]
    np.testing.assert_allclose(coarse[-1],ref,rtol=1e-6,atol=0)
    rows = []
    for length,(k,counts) in grids.items():
        p = power(table,field,k)
        def estimate(last):
            # Boundary halfway to the next possible integer squared radius.
            cut = np.log(k[0]*np.sqrt(round((k[last-1]/k[0])**2)+.5))
            tail = max(0.,ref-np.interp(cut,logk,cumul))
            tail2 = max(0.,squared[-1]-np.interp(cut,logk,squared))
            v = counts[:last] @ p[:last] / length**3 + tail
            # Real Gaussian fields have conjugate Fourier pairs.
            v2 = 2*((counts[:last] @ (p[:last]**2))/length**3 + tail2)/length**3
            return v, np.sqrt(v2)/v
        v, scatter = estimate(len(k))
        alt, _ = estimate(np.searchsorted(k,k[-1]/2))
        rows.append(dict(length=length, variance_ratio=v/ref, rms_ratio=np.sqrt(v/ref),
                         fraction_below_fundamental=np.interp(np.log(k[0]),logk,cumul)/ref,
                         fundamental_share=counts[0]*p[0]/length**3/v,
                         relative_variance_scatter=scatter, tail_switch_change=abs(alt-v)/ref))
    return dict(reference=ref, quadrature_change=abs(coarse[-1]/ref-1), rows=rows)


if __name__ == "__main__":
    grids = {length:shells(length) for length in LENGTHS}
    results = {}
    for label, path in zip(("qumond_seed","lcdm"),sys.argv[1:],strict=True):
        table = np.loadtxt(Path(path)/"transfer_z99.dat")
        results[label] = {field:measure(table,field,grids) for field in FIELDS}
        for name, report in results[label].items():
            print(label,name,"L, rms/ref, missing, variance scatter, tail sensitivity",file=sys.stderr)
            for r in report["rows"]:
                print(r["length"], *(f"{r[key]:.5g}" for key in
                      ("rms_ratio","fraction_below_fundamental","relative_variance_scatter","tail_switch_change")),
                      file=sys.stderr)
    print(json.dumps(results,indent=2,allow_nan=False))
