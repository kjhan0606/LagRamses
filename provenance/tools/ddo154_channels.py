"""Noiseless channel integration with fixed masks shared by the gravity models."""
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr

from ddo154_moments import velocity
from ddo154_response import extract,NODES


def synthesize(sigma,mean,width,column,sample,edges):
    """Return channel integrals, retaining the full line mixture within each beam."""
    if (not np.isfinite([sigma,mean,width]).all() or width.min()<=0 or sigma.min()<0
            or not np.isfinite(edges).all() or not np.all(np.diff(edges)<0)):
        raise ValueError("Invalid spectral inputs")
    high = ndtr((edges[0]-mean)/width)
    planes = []
    for edge in edges[1:]:
        low = ndtr((edge-mean)/width)
        planes.append(sample(column(sigma*(high-low))))
        high = low
    cube = np.asarray(planes)
    if not np.isfinite(cube).all() or cube.min() < -1.e-11*max(0.,cube.max()):
        raise ValueError("Invalid channel flux")
    return cube.clip(min=0.)


def reduce_line(cube,centers,mask):
    data = np.where(mask,cube,0.)
    flux = data.sum(axis=0)
    if np.any(flux<=0):
        raise ValueError("Missing masked spectrum")
    mean = centers@data/flux
    variance = np.sum(data*(centers[:,None]-mean)**2,axis=0)/flux
    return flux,mean,np.sqrt(variance)


def forward(payload,sigma,radius,x,sini,column,sample,width,ref_velocity,flux):
    report,rings,axis,w = payload
    header = json.loads(Path("headers.json").read_text())
    offset,sign = report["systemic_kms"],report["sense"]
    centers = np.array(header["velocity_kms"])-offset
    edges = np.array(header["edges_kms"])-offset
    if centers.shape!=(108,) or not np.all((edges[:-1]>centers)&(centers>edges[1:])):
        raise ValueError("Invalid channel grid")
    reference = synthesize(sigma,sign*ref_velocity,width,column,sample,edges)
    np.testing.assert_allclose(reference.sum(axis=0),flux,rtol=1.e-6,atol=1.e-10)
    intensity = reference/(-np.diff(edges)[:,None])
    masks = [(level,intensity>=level*intensity.max(axis=0)) for level in (0.,.05,.2)]
    selected = [m for m in report["models"] if m["box_kpc"]==64 and m["mesh"]==1024 and m["pressure"]]
    if len(selected)!=3:
        raise ValueError("Missing nominal models")
    for m in selected:
        speed = np.asarray(m["stream_kms"])
        v,_ = velocity(radius,x,sini,(NODES,speed,np.ones_like(speed)))
        cube = synthesize(sigma,sign*v,width,column,sample,edges)
        np.testing.assert_allclose(cube.sum(axis=0),flux,rtol=1.e-6,atol=1.e-10)
        analytic = sample(column(sigma*v))/flux
        variance = sample(column(sigma*(v*v+width*width)))/flux-analytic**2
        apparent = np.asarray(m["apparent_kms"])
        np.testing.assert_allclose(extract(rings,axis,analytic)[1],apparent,rtol=1.e-9)
        if np.any(variance<=0):
            raise ValueError("Nonpositive spectral variance")
        m["channels"] = []
        for level,keep in masks:
            mass,mean,disp = reduce_line(cube,centers,keep)
            intercept,rotation = extract(rings,axis,sign*mean)
            if min(rotation)<=0:
                raise ValueError("Nonpositive recovered rotation")
            m["channels"].append(dict(peak_fraction=level,intercept_kms=float(sign*intercept),
                apparent_kms=rotation.tolist(),bend_shift_dex=(w@(2*np.log10(rotation/apparent))).tolist(),
                min_retained=float(np.min(mass/flux)),total_retained=float(mass.sum()/flux.sum()),
                centroid_rms_kms=float(np.mean((sign*mean-analytic)**2)**.5),
                width_rms_kms=float(np.mean((disp-np.sqrt(variance))**2)**.5)))
    q, = [m for m in selected if m["model"]=="qumond"]
    differences = []
    for n in selected:
        if n is q:
            continue
        baseline = w@(2*np.log10(np.asarray(q["apparent_kms"])/n["apparent_kms"]))
        series = []
        for a,b in zip(q["channels"],n["channels"],strict=True):
            gap = w@(2*np.log10(np.asarray(a["apparent_kms"])/b["apparent_kms"]))
            shift = gap-baseline
            np.testing.assert_allclose(shift,np.subtract(a["bend_shift_dex"],b["bend_shift_dex"]),atol=1.e-12)
            series.append(dict(peak_fraction=a["peak_fraction"],gap_dex=gap.tolist(),
                               shift_dex=shift.tolist(),same_sign=(gap*baseline>0).tolist()))
        differences.append(dict(anchor=n["model"],continuous_gap_dex=baseline.tolist(),masks=series))
    report["channel_comparisons"] = differences
