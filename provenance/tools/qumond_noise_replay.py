"""Absolute signed field replay for the uniform linear MUSIC parent, before rescaling."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn

from qumond_parent_spectra import BOX, EDGES, N, correlations, lattice, modes, spline


def noise(path, mask, n):
    # MUSIC writes x planes with z contiguous. The GRAFIC reader uses z,y,x.
    if path.stat().st_size != 12+8*n**3:
        raise ValueError("Unexpected white noise extent")
    with path.open("rb") as stream:
        if not np.array_equal(np.fromfile(stream,"<i4",3),[n]*3):
            raise ValueError("Unexpected noise dimensions")
        cube = np.fromfile(stream,"<f8").reshape(n,n,n)
    if not np.isfinite(cube).all():
        raise ValueError("Nonfinite noise")
    return rfftn(cube.T,workers=1)[mask]/np.sqrt(n**3)


def prediction(white,k,wave,td,tt,pnorm,ns,vfact,box):
    # Normalized forward FFT of the output after MUSIC's unnormalized inverse FFT.
    amplitude = white*np.sqrt(pnorm*(2*np.pi/box)**3*k**ns)
    yield "ic_deltab",amplitude*td
    potential = 1j*vfact*amplitude*tt/k**2
    for axis,q in zip("xyz",wave,strict=True):
        yield "ic_velb"+axis,potential*q


def budget(actual, expected, weights, bound):
    # Parseval gives one budget across ALL modes, never a separate allowance per mode.
    residual = float(np.sqrt(np.sum(weights*abs(actual-expected)**2)))
    return dict(**correlations(actual,expected,weights),residual_rms=residual,
                residual_over_global_rounding_bound=residual/bound)


def run(archive,norm):
    mask,wave,k,w = lattice(N,BOX)
    white = noise(archive/"work_lcdm/wnoise_0008.bin",mask,N)
    if w.sum()!=(N-1)**3-1 or k.max()>=EDGES[-1]:
        raise ValueError("Incomplete mode support")
    result = {}
    for branch,key in (("lcdm","lcdm"),("qumond","qumond_baryon_only_gr")):
        cfg = norm[key]
        path, = [archive/f for f in cfg["archive_sha256"] if f.endswith("transfer_out_z49.dat")]
        if hashlib.sha256(path.read_bytes()).hexdigest()!=cfg["archive_sha256"][path.name]:
            raise ValueError("Wrong transfer table")
        table = np.loadtxt(path)
        folder = archive/("ics_"+branch)/"level_008"
        vfact = cfg["music_vfact_km_s_per_Mpc_h"]
        fields = {}
        for name,expected in prediction(white,k,wave,spline(table,2,k),spline(table,11,k),
                                        cfg["music_pnorm"],norm["reference"]["n_s"],vfact,BOX):
            actual,bound = modes(folder/name,mask,cfg["omega_m"],rounding=True)
            bands = []
            for lo,hi in zip(EDGES,EDGES[1:]):
                take = (lo<=k)&(k<hi)
                bands.append(dict(k_h_Mpc=[lo,hi],modes=int(w[take].sum()),
                                  **budget(actual[take],expected[take],w[take],bound)))
            fields[name] = dict(global_float32_rounding_rms_bound=bound,
                                retained=budget(actual,expected,w,bound),bands=bands)
        result[branch] = dict(music_pnorm=cfg["music_pnorm"],music_vfact=vfact,fields=fields)
    return dict(branches=result,mesh=N,box_Mpc_h=BOX,excluded="DC and Nyquist planes",
                scope="Raw GR inputs. No fitted amplitude, phase shift, gravity solve or evolution.")


if __name__=="__main__":
    report = run(Path(sys.argv[1]),json.loads(Path("normalization.json").read_text()))
    with Path("noise_replay.json").open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
