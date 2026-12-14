"""Matched high-k response in a common fully refined L12 window."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn
from scipy.ndimage import minimum_filter1d

from lcdm_g434_trace_density import grid
from lcdm_g434_mode_pairs import ratios, music_amplitudes


def choose(mask,centre,widths=(128,96,64)):
    """Closest full cube to the trace centroid. The mask is indexed z,y,x."""
    for n in widths:
        if n%2 or n>min(mask.shape):
            continue
        valid = (mask==1).astype(np.uint8)
        for axis in range(3):
            minimum_filter1d(valid,n,axis=axis,output=valid,mode="constant",cval=0)
        # Find nearest admissible centre plane by plane to bound memory.
        best = np.inf
        for z,plane in enumerate(valid):
            if (z-centre[0])**2>best:
                continue
            y,x = np.nonzero(plane)
            if not len(y):
                continue
            d = (z-centre[0])**2+(y-centre[1])**2+(x-centre[2])**2
            j = np.argmin(d)
            if d[j]<best:
                best = d[j]
                start = np.array([z,y[j],x[j]])-n//2
        if np.isfinite(best):
            window = tuple(slice(int(i),int(i+n)) for i in start)
            if mask[window].shape!=(n,n,n) or not np.all(mask[window]==1):
                raise ValueError("Invalid finest window")
            return window,n
    raise ValueError("No fully refined diagnostic cube")


def transform(field):
    n = len(field)
    w = np.hanning(n)
    taper = w[:,None,None]*w[None,:,None]*w[None,None,:]
    values = np.array(field,dtype=float)
    values -= (values*taper).sum()/taper.sum()
    values *= taper
    return rfftn(values,workers=1)


def shell_totals(a,b,ratio,ids,weights,count):
    predicted = a*ratio
    quantities = [abs(a)**2,abs(b)**2,abs(predicted)**2,(b*predicted.conj()).real,abs(b-predicted)**2]
    return np.array([np.bincount(ids,weights*q,minlength=count) for q in quantities])


def run(source,root):
    trace = json.loads((root/"trace_density.json").read_text())
    cells = np.floor(np.loadtxt(root/"g434/points.txt")*256).astype(int)
    centre = (((cells+trace["domain_shift_xyz"])%256+.5)*16).mean(axis=0)
    mask,origin = grid(source/"ics/level_012/ic_refmap",49)
    np.testing.assert_array_equal(origin,trace["origin_xyz"])
    window,n = choose(mask,(centre-origin)[::-1])
    spacing = 25./4096
    freq = np.fft.fftfreq(n,d=spacing)*2*np.pi
    kx = np.fft.rfftfreq(n,d=spacing)*2*np.pi
    k = np.sqrt(freq[:,None,None]**2+freq[None,:,None]**2+kx[None,None,:]**2)
    edges = np.array([64.,128.,256.,384.,np.pi/spacing,640.,768.,900.])
    select = k>=edges[0]
    weights = np.broadcast_to(np.where((kx==0)|(kx==kx[-1]),1.,2.),k.shape)[select]
    ids = np.searchsorted(edges,k[select],side="right")-1
    count = len(edges)-1
    modes = np.bincount(ids,weights,minlength=count)
    if len(modes)!=count or min(modes)<=0:
        raise ValueError("Empty or unassigned frequency band")
    amplitudes = []
    for path,z in ((source,49),(root,99)):
        signed,factor = ratios(path,z,k[select])
        amplitudes.append(music_amplitudes(path,k[select],signed,factor))

    rows = []
    for key,prefix in (("gas_density","ic_deltab"),("cdm_density","ic_posc"),
                       ("gas_velocity","ic_velb"),("cdm_velocity","ic_velc")):
        ratio = amplitudes[1][key]/amplitudes[0][key]
        sums = np.zeros((5,count))
        for axis in ([""] if prefix=="ic_deltab" else "xyz"):
            values = []
            for path,z in ((source,49),(root,99)):
                data,offset = grid(path/"ics/level_012"/(prefix+axis),z)
                np.testing.assert_array_equal(offset,origin)
                values.append(transform(data[window])[select])
            sums += shell_totals(*values,ratio,ids,weights,count)
        old,new,predicted,cross,residual = sums
        if not np.isfinite(sums).all() or np.any(sums[:3]<=0):
            raise ValueError("Invalid fine-grid mode powers")
        for i in range(count):
            rows.append(dict(field="cdm_displacement" if key=="cdm_density" else key,
                             k_min_h_Mpc=edges[i],k_max_h_Mpc=edges[i+1],modes=int(modes[i]),
                             power_z99_over_z49=new[i]/old[i],gain=cross[i]/predicted[i],
                             coherence=cross[i]/np.sqrt(new[i]*predicted[i]),
                             relative_rms=np.sqrt(residual[i]/predicted[i])))
    start = origin+np.array([sl.start for sl in window[::-1]])
    with (root/"fine_mode_pairs.json").open("x") as out:
        json.dump(dict(start_xyz=start.tolist(),width=n,spacing_Mpc_h=spacing,shells=rows,
                       scope="One tapered mask-selected patch. Mode coupling remains."),out,indent=2,allow_nan=False)
        out.write("\n")


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
