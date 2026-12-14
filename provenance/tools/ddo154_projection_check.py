"""Matched numerical shifts and smooth-profile leakage on the DDO 154 pilot."""
from itertools import product

import numpy as np

from ddo154_response import NODES

ANCHORS = ("sparc_m_l_0p5","zhang_photometry")
GRIDS = ((64,256),(64,512),(64,1024),(128,1024))


def contrasts(matrix,w,q,n):
    """Q minus nominal NFW. Replace only the log ratio for a smooth control."""
    if not np.isfinite([q,n]).all() or min(q.min(),n.min())<=0:
        raise ValueError("Invalid speed")
    design = np.vander(np.log10(NODES/210.),3)
    np.testing.assert_allclose(w@design[2:9],0.,atol=1.e-11)
    gap = 2*np.log10(q/n)
    trend = design@np.linalg.lstsq(design,gap,rcond=None)[0]
    center = np.sqrt(q*n)
    factor = 10**(.25*trend)

    def apparent(a,b):
        u,v = matrix@a,matrix@b
        if not np.isfinite([u,v]).all() or min(u.min(),v.min())<=0:
            raise ValueError("Invalid projected control")
        return w@(2*np.log10(u/v))

    signal = apparent(q,n)
    leakage = apparent(center*factor,center/factor)
    def smooth(v):
        return 10**(design@np.linalg.lstsq(design,np.log10(v),rcond=None)[0])

    a,b = smooth(q),smooth(n)
    for control in (a,b):
        np.testing.assert_allclose(w@(2*np.log10(control[2:9])),0.,atol=1e-11)
    both = apparent(a,b)
    return np.array([w@gap[2:9],signal,leakage,signal-leakage,
                     w@(2*np.log10(matrix@a)),
                     w@(2*np.log10(matrix@b)),both,signal-both])


def shifts(values):
    """Arrays ordered by sky step, force grid, diagnostic and bend."""
    if values.shape!=(2,4,8,2) or not np.isfinite(values).all():
        raise ValueError("Incomplete numerical comparison")
    coarse,fine = values
    # Use a strict componentwise screen. Never count configurations as replicates.
    gap = values[:,:,1]
    direction = np.sign(fine[2,1])
    margin = np.min(direction*gap-np.maximum(abs(values[:,:,2]),abs(values[:,:,6])),axis=(0,1))
    numerical = np.maximum.reduce([abs(coarse[:,1]-fine[:,1]).max(axis=0),
                                   abs(fine[2,1]-fine[1,1]),abs(fine[3,1]-fine[1,1])])
    return dict(reference=fine[2].tolist(),signed_margin_over_controls=margin.tolist(),
                numerical_shift=numerical.tolist(),
                clears_controls_and_shifts=(margin>numerical+1.e-11).tolist(),
                sky_max_abs=np.max(abs(coarse-fine),axis=0).tolist(),
                mesh_early=(fine[1]-fine[0]).tolist(),
                mesh_late=(fine[2]-fine[1]).tolist(),
                box=(fine[3]-fine[1]).tolist(),
                minimum=values.min(axis=(0,1)).tolist(),maximum=values.max(axis=(0,1)).tolist())


def audit(rows,w,files):
    grouped = {}
    for row in rows:
        root = tuple(row[k] for k in ("file","inc_deg","pa_deg","height_kpc"))
        data = row["response"]
        matrix = np.asarray(data["transfer"])
        models = data["models"]
        speeds = {(m["model"],m["pressure"],m["box_kpc"],m["mesh"]):np.asarray(m["stream_kms"])
                  for m in models}
        if len(speeds)!=24 or len(models)!=24:
            raise ValueError("Incomplete or duplicate model")
        key = (*root,row["pixel_arcsec"])
        if key in grouped:
            raise ValueError("Duplicate projection")
        grouped[key] = {}
        for anchor,pressure in product(ANCHORS,(False,True)):
            grouped[key][anchor,pressure] = [
                contrasts(matrix,w,speeds["qumond",pressure,b,g],speeds[anchor,pressure,b,g])
                for b,g in GRIDS]
    output = []
    roots = list(product(files,(64.,67.9),(223.1,226.1,229.1),(.2,.65)))
    if set(grouped)!={(*key,step) for key in roots for step in (1.5,.75)}:
        raise ValueError("Missing sky configuration")
    for key in roots:
        for anchor,pressure in product(ANCHORS,(False,True)):
            vals = np.array([grouped[(*key,step)][anchor,pressure] for step in (1.5,.75)])
            output.append(dict(file=key[0],inc_deg=key[1],pa_deg=key[2],height_kpc=key[3],
                               anchor=anchor,pressure=pressure,**shifts(vals)))
    return dict(units="dex",order=["intrinsic","apparent","smooth_ratio_apparent","apparent_minus_smooth",
                "smooth_qumond","smooth_nfw","both_smooth_gap","apparent_minus_both_smooth"],
                direction="QUMOND minus nominal NFW",pairs=output)
