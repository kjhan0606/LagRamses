"""Absolute signed field replay for the uniform linear MUSIC parent, before rescaling."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import irfftn, rfftn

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


def paired_convergence(states,k,w):
    """Isolate the two contributions to the signed transfer-weighted convergence residual."""
    # Each state holds -i k.v, velocity transfer, sqrt(pnorm)*vfact and a vector RMS bound.
    q,tq,fq,bq = states["qumond"]
    l,tl,fl,bl = states["lcdm"]
    if (min(fq,fl,bq,bl)<=0 or not np.isfinite([fq,fl,bq,bl]).all()
            or not all(a.shape==k.shape and np.isfinite(a).all() for a in (q,l,tq,tl,k,w))
            or np.any(k<=0) or np.any(w<=0)):
        raise ValueError("Invalid paired velocity inputs")
    # Divide out MUSIC normalization, never the signed transfer.
    left,right = q*(tl/fq),l*(tq/fl)
    # Predict each contribution from the same white field without subtracting
    # its common expected value in the direct measured difference.
    return left,right


def convergence_budget(states,white,k,w,ns,box):
    left,right = paired_convergence(states,k,w)
    _,tq,fq,bq = states["qumond"]
    _,tl,fl,bl = states["lcdm"]
    common = white*np.sqrt((2*np.pi/box)**3*k**ns)*tq*tl
    def row(take):
        weights = w[take]
        def rms(values):
            return float(np.sqrt(np.sum(weights*abs(values)**2)))
        a,b,c = left[take],right[take],common[take]
        # Cauchy-Schwarz within a mode, Parseval across modes, triangle
        # inequality between branches. Do not assume independent errors.
        qa = float(bq*np.max(k[take]*abs(tl[take]))/fq)
        lb = float(bl*np.max(k[take]*abs(tq[take]))/fl)
        measured = rms(a-b)
        eq,el = a-c,b-c
        if min(qa,lb,rms(b),rms(c))<=0:
            raise ValueError("Degenerate paired velocity band")
        return dict(modes=int(weights.sum()),relative_to_lcdm=measured/rms(b),
                    qumond_error_over_common=rms(eq)/rms(c),lcdm_error_over_common=rms(el)/rms(c),
                    signed_cross_over_common_power=float(np.sum(weights*(eq*el.conj()).real)/rms(c)**2),
                    qumond_over_rounding=rms(eq)/qa,lcdm_over_rounding=rms(el)/lb,
                    pair_over_rounding=measured/(qa+lb),pair_bound_over_lcdm=(qa+lb)/rms(b))
    return dict(retained=row(slice(None)),bands=[
        dict(k_h_Mpc=[a,b],**row((a<=k)&(k<b))) for a,b in zip(EDGES,EDGES[1:])])


def directional_bound(residual, weights, mask, wave, gains, powers):
    """Support of the real-space rounding box along a signed Fourier residual."""
    n = mask.shape[0]
    norm = float(np.sqrt(np.sum(weights*abs(residual)**2)))
    if not np.isfinite(norm):
        raise ValueError("Invalid velocity residual")
    if norm==0:
        return dict(status="zero_residual")
    direction = residual/norm
    grid = np.zeros(mask.shape,complex)
    limits = {}
    for branch,gain in gains.items():
        limits[branch] = []
        for axis,q in enumerate(wave):
            # Adjoint of -i q times the real transfer multiplier. irfftn
            # supplies the conjugate modes once, including the x=0 plane.
            grid[mask] = 1j*q*gain*direction
            dual = irfftn(grid,s=(n,)*3,norm="forward",workers=1)
            np.abs(dual,out=dual)
            np.ldexp(dual,powers[branch][axis],out=dual)
            limits[branch].append(float(dual.mean()))
            del dual
    bound = sum(map(sum,limits.values()))
    if not np.isfinite(bound) or bound<=0:
        raise ValueError("Unresolved directional bound")
    return dict(status="measured",residual_rms=norm,axis_bounds=limits,
                projected_bound=bound,residual_over_projected_bound=norm/bound)


def rounding_projection(states,mask,wave,k,w,powers,paired):
    left,right = paired_convergence(states,k,w)
    _,tq,fq,_ = states["qumond"]
    _,tl,fl,_ = states["lcdm"]
    gains = dict(qumond=tl/fq,lcdm=-tq/fl)
    residual = left-right
    del left,right
    for row in [paired["retained"],*paired["bands"]]:
        lo,hi = row.get("k_h_Mpc",(0.,np.inf))
        if hi<=16:
            continue
        selected = np.where((k>=lo)&(k<hi),residual,0.)
        check = directional_bound(selected,w,mask,wave,gains,powers)
        row["directional_rounding"] = check
        if check["status"]=="measured" and check["residual_over_projected_bound"] < row["pair_over_rounding"]*(1-1.e-10):
            raise ArithmeticError("Directional bound violates global Cauchy limit")


def verify_spectra(report,spectra):
    """Match an independent path which applies the target velocity conversion first."""
    for row,old in zip(report["paired_convergence"]["bands"],spectra["bands"],strict=True):
        if row["modes"]!=old["modes"] or row["k_h_Mpc"]!=old["k_h_Mpc"]:
            raise ValueError("Changed parent shell selection")
        reference = old["spectra"]["qumond_vs_lcdm"]["theta_cross_multiplied"]
        np.testing.assert_allclose(row["relative_to_lcdm"],reference["residual_over_second_rms"],
                                   rtol=1.e-9,atol=2.e-12)


def run(archive,norm):
    mask,wave,k,w = lattice(N,BOX)
    white = noise(archive/"work_lcdm/wnoise_0008.bin",mask,N)
    if w.sum()!=(N-1)**3-1 or k.max()>=EDGES[-1]:
        raise ValueError("Incomplete mode support")
    result,states,powers = {},{},{}
    for branch,key in (("lcdm","lcdm"),("qumond","qumond_baryon_only_gr")):
        cfg = norm[key]
        path, = [archive/f for f in cfg["archive_sha256"] if f.endswith("transfer_out_z49.dat")]
        if hashlib.sha256(path.read_bytes()).hexdigest()!=cfg["archive_sha256"][path.name]:
            raise ValueError("Wrong transfer table")
        table = np.loadtxt(path)
        folder = archive/("ics_"+branch)/"level_008"
        vfact = cfg["music_vfact_km_s_per_Mpc_h"]
        fields = {}
        powers[branch] = []
        divergence = np.zeros_like(white)
        vector_bound2 = 0.
        tt = spline(table,11,k)
        for name,expected in prediction(white,k,wave,spline(table,2,k),tt,
                                        cfg["music_pnorm"],norm["reference"]["n_s"],vfact,BOX):
            power = np.empty((N,)*3,np.int16) if name.startswith("ic_velb") else None
            actual,bound = modes(folder/name,mask,cfg["omega_m"],rounding=True,half_exponents=power)
            if name.startswith("ic_velb"):
                divergence -= 1j*wave["xyz".index(name[-1])]*actual
                vector_bound2 += bound**2
                powers[branch].append(power)
            bands = []
            for lo,hi in zip(EDGES,EDGES[1:]):
                take = (lo<=k)&(k<hi)
                bands.append(dict(k_h_Mpc=[lo,hi],modes=int(w[take].sum()),
                                  **budget(actual[take],expected[take],w[take],bound)))
            fields[name] = dict(global_float32_rounding_rms_bound=bound,
                                retained=budget(actual,expected,w,bound),bands=bands)
        states[branch] = divergence,tt,np.sqrt(cfg["music_pnorm"])*vfact,np.sqrt(vector_bound2)
        result[branch] = dict(music_pnorm=cfg["music_pnorm"],music_vfact=vfact,fields=fields)
    del actual,expected,divergence,tt
    paired = convergence_budget(states,white,k,w,norm["reference"]["n_s"],BOX)
    del white
    rounding_projection(states,mask,wave,k,w,powers,paired)
    return dict(paired_convergence=paired,branches=result,mesh=N,box_Mpc_h=BOX,excluded="DC and Nyquist planes",
                scope="Raw GR inputs. No fitted amplitude, phase shift, gravity solve or evolution.")


if __name__=="__main__":
    report = run(Path(sys.argv[1]),json.loads(Path("normalization.json").read_text()))
    verify_spectra(report,json.loads(Path("spectra.json").read_text()))
    with Path("noise_replay.json").open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
