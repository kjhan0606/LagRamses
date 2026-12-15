"""Signed baryon spectra of the two archived uniform GR seeds at common primordial amplitude."""
import hashlib
import json
from contextlib import ExitStack
from pathlib import Path

import numpy as np
from scipy.fft import rfftn
from scipy.interpolate import CubicSpline

from lcdm_g434_music_replay import open_field, read_plane

N = 256
BOX = 25.
EDGES = (.0,.5,1.,2.,4.,8.,16.,32.,56.)


def lattice(n, box):
    # GRAFIC planes have x contiguous. Drop zero and every Nyquist plane
    # so the longitudinal derivative has a unique signed wavevector.
    q = np.rint(np.fft.fftfreq(n)*n).astype(int)
    z,y,x = q[:,None,None],q[None,:,None],np.arange(n//2+1)[None,None,:]
    mask = (abs(z)<n//2)&(abs(y)<n//2)&(x<n//2)&((z*z+y*y+x*x)>0)
    iz,iy,ix = np.where(mask)
    wave = [v*(2*np.pi/box) for v in (ix,q[iy],q[iz])]
    return mask,wave,np.sqrt(sum(v*v for v in wave)),np.where(ix==0,1.,2.)


def modes(path, mask, omega, *, rounding=False, half_exponents=None):
    with ExitStack() as stack:
        stream, header, shape = open_field(stack,path)
        if shape != (N,N,N):
            raise ValueError("Wrong parent shape")
        np.testing.assert_allclose(np.frombuffer(header[12:],dtype="<f4"),
            [BOX/.6736/N,0,0,0,.02,omega,1-omega,67.36,.0493017],rtol=2.e-6,atol=0)
        cube = np.empty(shape)
        bound2 = 0.
        if half_exponents is not None and (not rounding or half_exponents.shape!=shape
                                           or half_exponents.dtype!=np.int16):
            raise ValueError("Expected int16 half-spacing exponent grid")
        for index,plane in enumerate(cube):
            plane[:] = read_plane(stream,N*N,path).reshape(N,N)
            if rounding:
                # Use the larger adjacent spacing at binade boundaries.
                exponent = np.frexp(plane)[1]
                power = np.where(plane==0,-150,np.maximum(exponent-25,-150))
                if half_exponents is not None:
                    half_exponents[index] = power
                half = np.ldexp(1.,power)
                bound2 += np.sum(half**2)
    field = rfftn(cube,workers=1)[mask]/N**3
    return (field,float(np.sqrt(bound2/N**3))) if rounding else field


def spline(table, column, k):
    x,y = table[:,0],table[:,column]
    if not (np.isfinite([x,y]).all() and np.all(np.diff(x)>0) and 0<x[0]<=k.min() and k.max()<=x[-1]):
        raise ValueError("Missing signed transfer support")
    positive = np.all(y>0)
    f = CubicSpline(np.log(x),np.log(y) if positive else y,bc_type="natural")
    result = f(np.log(k))
    return np.exp(result) if positive else result


def correlations(a,b,w):
    # Evaluate real cross-power. Compare two signed fields without dividing by transfer nodes.
    def dot(x,y):
        return (w*(x*y.conj()).real).sum()
    p,q,c = dot(a,a),dot(b,b),dot(a,b)
    if min(p,q)<=0 or not np.isfinite([p,q,c]).all():
        raise ValueError("Invalid shell power")
    return dict(correlation=float(c/np.sqrt(p*q)),rms_ratio=float(np.sqrt(p/q)),
                residual_over_second_rms=float(np.sqrt(dot(a-b,a-b)/q)))


def shell(data, k, weights, box):
    out = {}
    for name,(d,t,td,tt,factor) in data.items():
        def power(a,b):
            return float(box**3*np.average((a*b.conj()).real,weights=weights))
        out[name] = dict(P_delta=power(d,d),P_theta=power(t,t),P_delta_theta=power(d,t),
                         P_velocity_longitudinal=power(t*factor/k,t*factor/k),
                         delta_theta=correlations(d,t,weights),
                         delta_Ttheta_vs_theta_Tdelta=correlations(d*tt,t*td,weights))
    d,t,td,tt,_ = data["qumond"]
    b,u,tb,tu,_ = data["lcdm"]
    out["qumond_vs_lcdm"] = dict(density=correlations(d,b,weights),theta=correlations(t,u,weights),
                                 density_cross_multiplied=correlations(d*tb,b*td,weights),
                                 theta_cross_multiplied=correlations(t*tu,u*tt,weights))
    return out


def run(archive,norm):
    mask,wave,k,weights = lattice(N,BOX)
    if int(weights.sum())!=(N-1)**3-1 or k.max()>=EDGES[-1]:
        raise ValueError("Incomplete Fourier coverage")
    data = {}
    for branch,key in (("lcdm","lcdm"),("qumond","qumond_baryon_only_gr")):
        cfg = norm[key]
        path, = [archive/f for f in cfg["archive_sha256"] if f.endswith("transfer_out_z49.dat")]
        if hashlib.sha256(path.read_bytes()).hexdigest()!=cfg["archive_sha256"][path.name]:
            raise ValueError("Wrong transfer table")
        table = np.loadtxt(path)
        folder = archive/("ics_"+branch)/"level_008"
        amp = np.sqrt(norm["reference"]["force_pnorm"]/cfg["music_pnorm"])
        factor = cfg["target_vfact_km_s_per_Mpc_h"]
        np.testing.assert_allclose(cfg["music_vfact_km_s_per_Mpc_h"]*cfg["vfact_scale"],factor,rtol=1.e-12)
        d = amp*modes(folder/"ic_deltab",mask,cfg["omega_m"])
        t = np.zeros_like(d)
        for axis,q in zip("xyz",wave,strict=True):
            t -= 1j*q*modes(folder/("ic_velb"+axis),mask,cfg["omega_m"])
        t *= amp*cfg["vfact_scale"]/factor
        data[branch] = d,t,spline(table,2,k),spline(table,11,k),factor
    rows = []
    for lo,hi in zip(EDGES,EDGES[1:]):
        take = (lo<=k)&(k<hi)
        subset = {key:(d[take],t[take],td[take],tt[take],f) for key,(d,t,td,tt,f) in data.items()}
        rows.append(dict(k_h_Mpc=[lo,hi],modes=int(weights[take].sum()),high_k_sampling_warning=lo>=16,
                         spectra=shell(subset,k[take],weights[take],BOX)))
    return dict(reference=norm["reference"],box_Mpc_h=BOX,mesh=N,excluded="DC and Nyquist planes",
                scope="GR seeds rescaled in memory only. No MOND linear theory or evolution.",bands=rows)


if __name__=="__main__":
    import sys
    result = run(Path(sys.argv[1]),json.loads(Path("normalization.json").read_text()))
    with Path("spectra.json").open("x") as stream:
        json.dump(result,stream,allow_nan=False,indent=2)
