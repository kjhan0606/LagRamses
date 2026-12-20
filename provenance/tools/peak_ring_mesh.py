"""Test force resolution using circular averages in a high-redshift pilot volume."""
from pathlib import Path
import json
import sys

import h5py
import numpy as np
from scipy.ndimage import map_coordinates

from peak_aperture import centres, measure
from peak_cut13_compare import read, restrict, physical_units
from peak_eint_gate import reject_negative_internal_energy

RADII = np.array([365.,729.,1458.,2916.])
NPHI = 512
norm = np.linalg.norm


def circular(g, spacing, centre_offsets, radii):
    """Return inward acceleration and quadrupole in three Cartesian planes."""
    shape = np.array(g.shape[1:])
    mid = (shape-1)/2
    t = np.arange(NPHI)*2*np.pi/NPHI
    basis = np.array([np.cos(t),np.sin(t)])
    angles = np.array([np.ones_like(t),2*np.cos(2*t),2*np.sin(2*t)])
    out = np.empty((2,len(radii),3,len(centre_offsets),3))
    for k,r in enumerate(radii):
        for j in range(3):
            dims = [j,(j+1)%3]
            dirs = np.zeros((3,NPHI))
            dirs[dims] = basis
            pos = (mid+centre_offsets)[:,:,None]+dirs[None]*r/spacing
            assert pos.min()>=0 and np.all(pos<=(shape-1)[None,:,None])
            inward = -sum(map_coordinates(g[m],pos.transpose(1,0,2),order=1,prefilter=False,
                                          mode="constant",cval=np.nan)*dirs[m] for m in dims)
            for l,s in enumerate((1,2)):
                out[l,k,j] = inward[:,::s] @ angles[:,::s].T / (NPHI//s)
    assert np.isfinite(out).all()
    return out


def controls():
    x,y,z = np.indices((32,)*3)-15.5
    g = np.array([10-3*x,5-y,11-2*z])
    radii = np.array([2.,4.,7.])
    a = circular(g,1.,np.array([[0,0,0],[1,-2,3]]),radii)
    for i,r in enumerate(radii):
        np.testing.assert_allclose(a[:,i,0,:,:],np.broadcast_to([2*r,r,0.],(2,2,3)),atol=1.e-12)
    np.testing.assert_allclose(np.diff(a/radii[None,:,None,None,None],axis=1),0,atol=1.e-13)
    b = circular(restrict(g),2.,np.array([[0,0,0],[.5,-1,1.5]]),radii)
    np.testing.assert_allclose(a,b,atol=1.e-12)


def compare(a,b):
    assert a.shape==b.shape and norm(b)>0
    return dict(relative=norm(a-b)/norm(b),rms=np.sqrt((b*b).sum()/b.shape[0]/b.shape[1]),
                cosine=np.vdot(a,b)/norm(a)/norm(b))


def report(data):
    out = {}
    for name in ("q","n","l","q-n","q-l"):
        if "-" in name:
            x,y = name.split("-")
            a = data[x]-data[y]
        else:
            a = data[name]
        results = out[name] = {}
        for key in ("inward","quadrupole","change"):
            if key=="change":
                v = a[...,0:1]
                # An affine gravitational field gives a mean proportional to radius.
                v = v[:,:,1:] - v[:,:,:-1]*(RADII[1:]/RADII[:-1])[None,None,:,None,None,None]
            else:
                v = a[...,0:1] if key=="inward" else a[...,1:]
            rows = []
            for i in range(v.shape[2]):
                c,s,f = v[:,0,i]
                row = dict(coarse_vs_fine=compare(c,f),coarse_vs_averaged=compare(c,s),
                           averaged_vs_fine=compare(s,f),quadrature=compare(v[2,1,i],f))
                if key=="inward":
                    row.update(positive=int((f>0).sum()),sign_flips=int(((c>0)!=(f>0)).sum()))
                rows.append(row)
            results[key] = rows
    return out


def run(step):
    epoch = {8:.01007596192292711,160:.011699877790578905}[step]
    data = {}
    for b in "qnl":
        ref = json.loads(Path(b+".json").read_text())
        np.testing.assert_allclose(ref["epoch"],epoch,rtol=1.e-11)
        samples = []
        for level in (13,14):
            root = Path(b+str(level))
            reject_negative_internal_energy((root/f"rank_{i}.log").read_text()
                                            for i in range(8 if b=="l" else 16))
            dump = 2 if b=="q" and level==14 and step==160 else 1
            path = root/f"output_{dump:05d}/data_{dump:05d}.h5"
            with h5py.File(path) as h:
                attr = lambda k: h["header"].attrs[k].item()
                units = physical_units(path,attr("aexp"),attr("boxlen_ini"),attr("h0"),attr("omega_m"))
            dx = units.box_kpc*1000/16384
            np.testing.assert_allclose(dx,ref["dx14_pc"][b+str(level)],rtol=1.e-12)
            g = read(b,level,expected_epoch=epoch,dump=dump,step=step,native=True)
            shared = restrict(g) if level==14 else g
            for radius in (365,729,1000):
                v = measure(shared,radius/dx,1458/dx)
                np.testing.assert_allclose(norm(v)/np.sqrt(len(v)),
                    ref["inner_pc"][str(radius)][b]["rms"+str(level)],rtol=1.e-9,atol=0)
            samples.append(circular(shared,2*dx,centres/2,RADII))
            if level==14:
                samples.append(circular(g,dx,centres,RADII))
            del shared,g
        data[b] = np.stack(samples)
    np.savez_compressed("rings.npz",centres=centres,radii_pc=RADII,**data)
    print(json.dumps(dict(epoch=epoch,step=step,radii_pc=RADII.tolist(),dx14_pc=dx,
                          centres=len(centres),samples=NPHI,models=report(data)),indent=2,allow_nan=False))


if __name__=="__main__":
    controls()
    run(int(sys.argv[1]))
