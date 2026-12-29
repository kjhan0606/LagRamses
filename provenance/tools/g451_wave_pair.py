"""G451 gas-only QUMOND controls from the same signed density and velocity modes."""
import hashlib
import json
import struct
import sys
from pathlib import Path

import numpy as np
from scipy.fft import fftn
from scipy.interpolate import CubicSpline

from lcdm_g434_trace_density import grid, traced

N, L = 256, 25.
DK = 2*np.pi/L
FIELDS = ["ic_deltab", "ic_velbx", "ic_velby", "ic_velbz"]
OM = .0493017
RADII = (8, 32)


def get_modes(seed):
    """The origin of the inverse transform is the first base-cell centre."""
    fn = seed/"q/wnoise_0008.bin"
    np.testing.assert_array_equal(np.fromfile(fn, "<i4", 3), [N]*3)
    assert fn.stat().st_size == 12+8*N**3
    white = np.memmap(fn, dtype="<f8", mode="r", offset=12, shape=(N,)*3)
    j = np.arange(-max(RADII), max(RADII)+1)
    axes = np.ix_(j, j, j)
    coeff = fftn(white, norm="ortho")[axes]
    k2 = sum(x*x for x in axes)
    use = (k2>0) & (k2<=max(RADII)**2)
    k = DK*np.sqrt(k2[use])
    amp = coeff[use]*np.sqrt(3.02318319258e-11 * DK**3 * k**.965)
    table = np.loadtxt("original.dat")
    np.testing.assert_array_equal(table[:,11], table[:,12])
    with np.load("samples.npz", allow_pickle=False) as a:
        assert a["redshift"].item() == 99.
        extended = np.column_stack((a["q_Mpc_inv"]/.6736, a["transfer"]))
    settings = json.loads(Path("settings.json").read_text())
    assert settings["omega_cdm"] == 0 and settings["omega_b"] == OM
    assert settings["transfer_fields"] == ["delta_baryon", "v_newtonian_baryon"]
    vf = settings["H_km_s_Mpc"]/(100*.6736)
    np.testing.assert_allclose(vf, 241.915681768, rtol=1.e-8)
    grids = {}
    for label, t, scale in (("original",table[:,[0,2,11]],241.915681768),
                            ("extended",extended,vf)):
        assert t[0,0] < k.min() and t[-1,0] > k.max()
        d,v = CubicSpline(np.log(t[:,0]), t[:,1:], bc_type="natural",
                          extrapolate=False)(np.log(k)).T
        g = np.zeros((4,)+k2.shape, complex)
        g[0][use] = amp*d
        for i,q in enumerate(axes):
            g[i+1][use] = 1j*scale*amp*v*DK*np.broadcast_to(q,k2.shape)[use]/k**2
        np.testing.assert_allclose(g, g[:,::-1,::-1,::-1].conj(), rtol=1e-10, atol=1e-18)
        np.testing.assert_allclose(sum(-1j*DK*q*f for q,f in zip(axes,g[1:]))[use],
                                   scale*amp*v, rtol=1.e-12)
        grids[label] = g
    return j, k2, grids, vf


def waves(g,j,k2,r):
    keep = np.abs(j)<=r
    return np.where(k2<=r*r,g,0)[np.ix_(keep,keep,keep)]


def planes(c, origin, shape, level):
    """Fourier sum on the true nested coordinates. Do not periodically tile a patch."""
    r = len(c)//2
    j = np.arange(-r,r+1)
    factors = []
    for start,n in zip(origin,shape[::-1]):
        coords = (start+np.arange(n)+.5)/2**(level-8)-.5
        factors.append(np.exp(2j*np.pi/N*coords[:,None]*j))
    x,y,z = factors
    a = (x@c.reshape(len(j),-1)).reshape(len(x),len(j),len(j))
    b = (y@a.transpose(1,2,0).reshape(len(j),-1)).reshape(len(y),len(j),len(x))
    b = b.transpose(1,0,2).reshape(len(j),-1)
    for start in range(0,len(z),16):
        f = (z[start:start+16]@b).reshape(-1,len(y),len(x))
        assert abs(f.imag).max()<2e-13
        yield f.real


def write_field(template, dst, c, level):
    data, offset = grid(template,99,level,omega_m=OM)
    marker = struct.pack("<i",4*data.shape[1]*data.shape[2])
    with template.open("rb") as source, dst.open("xb") as out:
        out.write(source.read(56))
        for slab in planes(c,offset,data.shape,level):
            assert np.isfinite(slab).all()
            if template.name=="ic_deltab":
                assert slab.min()>-1
            for plane in slab:
                out.write(marker)
                out.write(plane.astype("<f4").tobytes())
                out.write(marker)
    assert dst.stat().st_size == template.stat().st_size
    with dst.open("rb") as f:
        h = hashlib.sha256()
        for chunk in iter(lambda:f.read(1048576), b""):
            h.update(chunk)
        digest = h.hexdigest()
    read, start = grid(dst,99,level,omega_m=OM)
    np.testing.assert_array_equal(start,offset)
    assert read.shape==data.shape
    return read, data, offset, digest


def sums(x):
    x = x.reshape(len(x),16,16,16)
    centred = x-x.mean()
    small = x-x.mean(axis=(1,2,3),keepdims=True)
    p = np.arange(16)-7.5
    for axis in (1,2,3):
        shape = [1]*4
        shape[axis] = 16
        w = p.reshape(shape)
        small -= (small*w).sum(axis=(1,2,3),keepdims=True)*w/(256*(p@p))
    return np.array([np.mean(centred**2),np.mean(small**2)])


def main(seed):
    xyz = np.genfromtxt("parent_cells.csv.gz",delimiter=",",names=True)
    xyz = np.column_stack([xyz[k] for k in ("ix","iy","iz")]).astype(int)
    assert xyz.shape==(2015,3)
    j,k2,coeff,vf = get_modes(seed)
    report = dict(z=99, box_Mpc_h=L, parents=len(xyz), vfact=vf,
                  cutoffs=RADII, ms_columns=["regional","after_parent_affine_fit"],
                  base={}, region={}, masks={}, counts={str(r):int(((k2>0)&(k2<=r*r)).sum()) for r in RADII})
    raw = seed/"q/ics"
    ic = Path("scratch")
    ic.mkdir()
    digest = []
    for level in range(8,13):
        path = raw/f"level_{level:03d}"
        assert {p.name for p in path.iterdir()}==set(FIELDS+["ic_refmap","ic_pvar_00001"])
        mask, m0 = grid(path/"ic_refmap",99,level,omega_m=OM)
        tracer, t0 = grid(path/"ic_pvar_00001",99,level,omega_m=OM)
        np.testing.assert_array_equal(m0,t0)
        assert mask.shape==tracer.shape
        report["masks"][str(level)] = dict(shape_zyx=list(mask.shape), offset_xyz=m0.tolist())
        for i,name in enumerate(FIELDS):
            inputs = {}
            for r in RADII:
                c = waves(coeff["extended"][i],j,k2,r)
                file = ic/f"j{r}_l{level}_{name}"
                read, actual, start, sha = write_field(path/name,file,c,level)
                digest.append(f"{sha}  {file.name}\n")
                np.testing.assert_array_equal(start,m0)
                assert read.shape==mask.shape
                if level==8:
                    a = fftn(read.astype(float).T)/N**3
                    if not inputs:
                        saved = (fftn(actual.astype(float).T)/N**3)[np.ix_(j,j,j)]
                    lam = (k2>0)&(k2<=r*r)
                    # Count leakage explicitly, without subtracting nearly equal norms.
                    low = a[np.ix_(j,j,j)]
                    low_error = np.linalg.norm(low[lam]-coeff["extended"][i][lam])
                    a[np.ix_(j,j,j)] = np.where(lam,0,low)
                    ratio = np.linalg.norm(a)/np.linalg.norm(c)
                    assert ratio<5.e-8 and low_error < 5.e-8*np.linalg.norm(c)
                    inputs[r] = low[lam]
                    if r==32:
                        ll = (k2>0)&(k2<=8**2)
                        denom = np.linalg.norm(low[ll])
                        drift = np.linalg.norm(low[ll]-inputs[8])/denom
                        assert drift < 1.e-8
                        report["base"][name]["shared_relative_difference"] = drift
                    err = {}
                    for tag,idx in (("long",(k2>0)&(k2<=64)),("band",(k2>64)&(k2<=1024))):
                        orig = coeff["original"][i][idx]
                        err[tag] = dict(rms=np.linalg.norm(orig),
                                        saved_error=np.linalg.norm(saved[idx]-orig)/np.linalg.norm(orig),
                                        table_change=np.linalg.norm(coeff["extended"][i][idx]-orig)/np.linalg.norm(orig))
                    report["base"].setdefault(name,{}).update({str(r):dict(leakage=ratio,
                         inside_error=low_error/np.linalg.norm(c)), "vs_original":err})
                    del a
                if level==12:
                    inputs[r] = traced(mask,read,start,xyz)
                    if r==32:
                        saved = traced(mask,actual,start,xyz)
                        original = {}
                        for cut in RADII:
                            co = waves(coeff["original"][i],j,k2,cut)
                            field = np.concatenate(list(planes(co,start,actual.shape,level)))
                            original[cut] = traced(mask,field,start,xyz)
                            del field
                        features = dict(saved=saved, added_band=inputs[32]-inputs[8],
                                        saved_minus_cut8=saved-inputs[8], saved_minus_cut32=saved-inputs[32],
                                        saved_minus_original32=saved-original[32],
                                        table_change32=inputs[32]-original[32].astype("<f4"),
                                        quantization32=original[32].astype("<f4")-original[32])
                        report["region"][name] = {k:sums(v).tolist() for k,v in features.items()}
                        del features,original,saved
                del read,actual
                file.unlink()  # This job's private round-trip file only.
        print("Validated both cuts at level",level,flush=True)
    ic.rmdir()
    for kind, names in (("delta",FIELDS[:1]),("velocity_km_s",FIELDS[1:])):
        stats = report["region"]
        report[kind] = {key:np.sqrt(sum(np.asarray(stats[f][key]) for f in names)).tolist()
                        for key in stats[names[0]]}
        print(kind,report[kind],flush=True)
    Path("grafic.sha256").write_text("".join(digest))
    Path("control.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main(Path(sys.argv[1]))
