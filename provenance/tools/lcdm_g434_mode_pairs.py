"""Signed epoch response on the registered periodic Group 434 parent grid."""
import json
from pathlib import Path
import re
import sys

import numpy as np
from scipy.fft import rfftn
from scipy.io import FortranFile

EDGES = np.array([1,2,4,8,16,32,48,64])
BOX = 25.
N = 256


def gas_zero_mode(data):
    """Bound the parent contrast mean after a single binary32 output rounding."""
    if data.ndim!=3 or data.shape!=(N,N,N) or not np.isfinite(data).all():
        raise ValueError("Require a finite full periodic parent grid")
    total = 0.
    rounding = 0.
    for plane in data:
        # Half the larger adjacent step at powers of two is conservative.
        values = plane.astype(np.float32)
        if not np.array_equal(values,plane):
            raise ValueError("Expected exact promoted binary32 samples")
        total += values.sum(dtype=np.float64)
        rounding += .5*np.spacing(np.abs(values)).sum(dtype=np.float64)
    mean = float(total/data.size)
    bound = float(rounding/data.size)
    if not np.isfinite(bound):
        raise ValueError("Unbounded binary32 spacing")
    # Allow for summation and subtraction in the generator and reader.
    tolerance = bound+1.e-12
    return dict(cells=data.size,mean_delta=mean,half_step_bound=bound,
                tolerance=tolerance,consistent_with_zero=abs(mean)<=tolerance)


def modes(path,z,select,dc=None):
    with FortranFile(path,"r") as f:
        header = f.read_record(np.uint8)
        if header.size!=48 or tuple(header[:12].view("<i4"))!=(N,N,N):
            raise ValueError("Unexpected parent grid")
        np.testing.assert_allclose(header[12:].view("<f4"),
                                   [BOX/.6736/N,0,0,0,1/(1+z),.315,.685,67.36,.0493017],
                                   rtol=2e-6,atol=0)
        data = np.empty((N,N,N),dtype=float)
        for plane in data:
            plane[:] = f.read_reals("<f4").reshape(N,N)
    if not np.isfinite(data).all():
        raise ValueError(f"Nonfinite data in {path}")
    if dc is not None:
        dc.update(gas_zero_mode(data))
    return rfftn(data,workers=1)[select]/N**3


def metrics(measured,predicted,weights):
    power = np.sum(weights*abs(predicted)**2)
    actual = np.sum(weights*abs(measured)**2)
    if not np.isfinite([power,actual]).all() or min(power,actual)<=0:
        raise ValueError("Empty or invalid mode power")
    cross = np.sum(weights*(measured*predicted.conj()).real)
    residual = np.sum(weights*abs(measured-predicted)**2)
    return dict(gain=float(cross/power),correlation=float(cross/np.sqrt(power*actual)),
                power_ratio=float(actual/power),relative_rms=float(np.sqrt(residual/power)))


def ratios(root,z,k,work="g434"):
    table = np.loadtxt(root/f"200/transfer_z{z}.dat")
    if (table.shape[1]!=13 or not np.isfinite(table).all() or np.any(np.diff(table[:,0])<=0)
            or not 0<table[0,0]<=k.min() or table[-1,0]<k.max()):
        raise ValueError("Invalid CAMB table or insufficient support")
    # Linear interpolation of signed transfer values, not power amplitudes.
    values = [np.interp(np.log(k),np.log(table[:,0]),table[:,i]) for i in (1,2,10,11)]
    raw = (root/work/"music.conf_log.txt").read_text()
    factor, = re.findall(r"cosmology/vfact\s*=\s*([0-9.eE+-]+)",raw)
    factor = float(factor)
    if not np.isfinite(factor) or factor<=0:
        raise ValueError("Invalid MUSIC vfact")
    return dict(cdm_density=values[0],gas_density=values[1],cdm_velocity=values[2]*factor,
                gas_velocity=values[3]*factor),factor


def music_amplitudes(root,k,transfers,factor,work="g434"):
    table = np.loadtxt(root/work/"input_powerspec.txt")
    if (table.shape[1]!=7 or not np.isfinite(table).all() or np.any(table[:,:5]<=0)
            or np.any(np.diff(table[:,0])<=0) or table[0,0]>k.min() or table[-1,0]<k.max()):
        raise ValueError("Invalid MUSIC power or insufficient support")
    amplitudes = {}
    for col,name in enumerate(("cdm_density","cdm_velocity","gas_density","gas_velocity"),1):
        power = np.interp(np.log(k),np.log(table[:,0]),np.log(table[:,col]))
        amplitudes[name] = np.sign(transfers[name])*np.exp(.5*power)
        if name.endswith("_velocity"):
            amplitudes[name] *= factor
    return amplitudes


def fields(root,z,select,wave,dc=None):
    directory = root/"ics/level_008"
    result = {"gas_density":modes(directory/"ic_deltab",z,select,dc)}
    for name,prefix in (("cdm_density","ic_posc"),("cdm_velocity","ic_velc"),("gas_velocity","ic_velb")):
        result[name] = sum(-1j*q*modes(directory/(prefix+axis),z,select)
                           for axis,q in zip("xyz",wave,strict=True))
    return result


def predictions(old,first,second):
    predicted = {}
    for key in old:
        if np.any(first[key]==0):
            raise ValueError(f"Undefined transfer ratio for {key}")
        predicted[key] = old[key]*(second[key]/first[key])
    # Do not divide by a potentially vanishing relative transfer.
    predicted["relative_velocity"] = predicted["gas_velocity"]-predicted["cdm_velocity"]
    return predicted


def parent_modes():
    freq = np.rint(np.fft.fftfreq(N)*N).astype(int)
    r2 = freq[:,None,None]**2+freq[None,:,None]**2+np.arange(N//2+1)[None,None,:]**2
    select = (r2>=1)&(r2<EDGES[-1]**2)
    iz,iy,ix = np.where(select)
    weight = np.where(ix==0,1.,2.)
    radius = np.sqrt(r2[select])
    k = radius*2*np.pi/BOX
    wave = [i*2*np.pi/BOX for i in (ix,freq[iy],freq[iz])]
    return select,weight,radius,k,wave


def run(source,root):
    select,weight,radius,k,wave = parent_modes()
    first,f49 = ratios(source,49,k)
    second,f99 = ratios(root,99,k)
    old = fields(source,49,select,wave)
    predicted = predictions(old,first,second)
    normalized = predictions(old,music_amplitudes(source,k,first,f49),music_amplitudes(root,k,second,f99))
    measured = fields(root,99,select,wave)
    measured["relative_velocity"] = measured["gas_velocity"]-measured["cdm_velocity"]
    rows = []
    for lo,hi in zip(EDGES[:-1],EDGES[1:]):
        take = (radius>=lo)&(radius<hi)
        rows.append(dict(k_min_h_Mpc=lo*2*np.pi/BOX,k_max_h_Mpc=hi*2*np.pi/BOX,
                         full_mode_count=int(weight[take].sum()),
                         camb_transfer_with_music_vfact={
                             m:metrics(measured[m][take],predicted[m][take],weight[take]) for m in measured},
                         music_input_with_camb_sign={
                             m:metrics(measured[m][take],normalized[m][take],weight[take]) for m in measured}))
    with (root/"parent_mode_pairs.json").open("x") as out:
        json.dump(dict(vfact_z49=f49,vfact_z99=f99,shells=rows),out,allow_nan=False,indent=2)
        out.write("\n")


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
