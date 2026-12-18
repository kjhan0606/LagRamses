"""Create the seed-zero full parent pair and test its GRAFIC fields in Fourier space."""
from configparser import ConfigParser
from contextlib import ExitStack
import json
from pathlib import Path
import struct
import sys

import numpy as np
from scipy.fft import rfftn

from lcdm_g434_music_replay import open_field, read_plane
from qumond_parent_spectra import correlations, lattice, spline

N = 256
BOX = 100.


def white():
    return np.random.default_rng([20261218,293,0]).standard_normal((N,)*3)


def prepare():
    # The diagnostic uses x,y,z order. MUSIC stores its raw cache with z contiguous.
    with Path("wnoise_0008.bin").open("xb") as out:
        np.array([N]*3,dtype="<i4").tofile(out)
        white().astype("<f8").tofile(out)
    for key in ("q","l"):
        cfg = ConfigParser(interpolation=None)
        cfg.optionxform=str
        root = Path(key)
        cfg.read(root/"donor.conf")
        cfg["setup"].update(boxlength="100",levelmax="8")
        cfg["random"]["restart"]="yes"
        cfg["output"]["filename"]="../ics"
        cfg["cosmology"]["transfer_file"]="../transfer_z99.dat"
        with (root/"work/music.conf").open("x") as out:
            cfg.write(out)


def field(path,omega,mask):
    with ExitStack() as stack:
        stream,header,shape = open_field(stack,path)
        assert shape == (N,)*3
        np.testing.assert_allclose(struct.unpack("<3i9f",header)[3:],
            [BOX/.6736/N,0,0,0,.01,omega,1-omega,67.36,.0493017],rtol=2.e-6,atol=0)
        cube = np.empty(shape)
        for plane in cube:
            plane[:] = read_plane(stream,N*N,path).reshape(N,N)
    if not np.isfinite(cube).all() or (path.name=="ic_deltab" and cube.min()<=-1):
        raise ValueError(f"Invalid IC field {path}")
    return rfftn(cube)[mask]/N**3


def verify():
    norm = json.loads(Path("normalization.json").read_text())
    mask,wave,k,weights = lattice(N,BOX)
    w = rfftn(white().T)[mask]/N**1.5
    amp = w*np.sqrt(norm["force_pnorm"]*(2*np.pi/BOX)**3*k**norm["nspec"])
    report = {}
    for key,omega,vkey in (("q",.0493017,"velocity_factor_km_s_per_Mpc_h"),("l",.315,"lcdm_velocity_factor")):
        root = Path(key)
        table = np.loadtxt(root/"transfer_z99.dat")
        folder = root/"ics/level_008"
        def compare(name,prediction):
            result = correlations(field(folder/name,omega,mask),prediction,weights)
            print(key,name,result,file=sys.stderr,flush=True)
            report[key+"/"+name] = result
        compare("ic_deltab",amp*spline(table,2,k))
        for prefix,col,factor in [("ic_velb",11,norm[vkey])]+([] if key=="q" else
                                [("ic_velc",10,norm[vkey]),("ic_posc",1,1.)]):
            psi = 1j*amp*spline(table,col,k)*factor/k**2
            for axis,ki in zip("xyz",wave,strict=True):
                compare(prefix+axis,ki*psi)
    print(json.dumps(report,indent=2,allow_nan=False),flush=True)
    if len(report)!=14 or any(v["residual_over_second_rms"]>3.e-6 for v in report.values()):
        raise ValueError("Field mismatch")


if __name__=="__main__":
    if sys.argv[1]=="prepare":
        prepare()
    else:
        verify()
