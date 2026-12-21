"""Sum the omitted velocity band directly on six periodic Fourier lattices."""
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from lcdm_g434_trace_density import grid, traced
from qumond_parent_spectra import spline

L = 1600
DX = 25/256
PROPER = 10/.6736
M = np.arange(-63, 64)
BAND = (.01, 2*np.pi/25)
TEST = np.array([[5, -3, 2], [61, 0, 0], [13, 42, -40]])*2*np.pi/L


def coefficients(seed, b, cells):
    source = seed/b/"ics/level_012"
    om = .315 if b == "l" else .0493017
    mask, offset = grid(source/"ic_refmap", 99, omega_m=om)
    delta, offset2 = grid(source/"ic_deltab", 99, omega_m=om)
    np.testing.assert_array_equal(offset, offset2)
    child = ((np.indices((16,)*3).reshape(3,-1)[::-1].T+.5)/16-.5)*DX
    # Accumulate the mass and two internal moments about each parent centre.
    t = np.empty((len(cells), 13))
    basis = np.column_stack([np.ones(len(child)), child, (child[:, :, None]*child[:, None, :]).reshape(-1,9)])
    for i in range(0,len(cells),64):
        sl = slice(i,i+64)
        rho = 1+traced(mask, delta, offset, cells[sl])
        assert rho.min() > 0
        t[sl] = rho @ basis
    mass = t[:,0].sum()
    t /= mass
    mean = t[:,0] @ (cells*DX)+t[:,1:4].sum(axis=0)
    x = cells*DX-mean
    a = x*t[:,:1]+t[:,1:4]
    np.testing.assert_allclose(a.sum(axis=0),0,atol=1e-12)
    s = t[:,4:].reshape(-1,3,3)
    bmat = x[:,:,None]*t[:,None,1:4]+s
    r2 = np.trace(s, axis1=1,axis2=2)
    bound = .5*(np.linalg.norm(x,axis=1)+np.linalg.norm(child,axis=1).max()) @ r2
    r = np.sqrt(np.trace(bmat.sum(axis=0))+np.sum(x*a))*PROPER
    # Direct evaluation at three oblique/axial k includes every child, without expansion.
    exact = np.zeros(TEST.shape,complex)
    h = np.exp(1j*child@TEST.T)
    for i in range(0,len(cells),64):
        sl = slice(i,i+64)
        w = (1+traced(mask,delta,offset,cells[sl]))/mass
        f = np.exp(1j*x[sl]@TEST.T)
        exact += np.einsum("ij,ik->jk",f*(w@h),x[sl])+((w.T@f)*h).T@child
    return a,bmat,x,r,bound,exact


def transform(vals,cells,x):
    # x is the offset from the gas centre of mass. The lattice has the same
    # spacing for every parent, so each axis can be transformed separately.
    start = cells.min(axis=0)
    shape = tuple(cells.max(axis=0)-start+1)
    arr = np.zeros(shape)
    arr[tuple((cells-start).T)] = vals
    for j in range(3):
        p = np.arange(shape[j])*DX+x[:,j].min()
        h = np.exp((2j*np.pi/L)*np.outer(M,p))
        arr = np.moveaxis(np.tensordot(h,arr,axes=(1,0)),0,-1)
    return arr


def measure(key, b, wave, k, idx, old):
    with gzip.open(key+".csv.gz","rt") as f:
        rows = list(csv.DictReader(f))
    c = np.array([[int(row["zoom_i"+a]) for a in "xyz"] for row in rows])
    seed = Path(json.loads(Path(key+".json").read_text())["seed"])
    a,mat,x,r,bound,exact = coefficients(seed,b,c)
    np.testing.assert_allclose(r,float(old[b+b+"_r_rms"]),rtol=1e-11)
    amp = np.empty(wave.shape,complex)
    for j in range(3):
        amp[:,j] = transform(a[:,j],c,x)[idx]
        for i in range(3):
            amp[:,j] += 1j*wave[:,i]*transform(mat[:,j,i],c,x)[idx]
    for v,u in zip(TEST,exact,strict=True):
        at, = np.where(np.linalg.norm(wave-v,axis=1)<1e-12)[0]
        assert np.linalg.norm(amp[at]-u) <= bound*(v@v)+2e-13
    # Interpolate the signed transfer once per shell.
    file, = [row.split(" = ")[1] for row in (seed/b/"music.conf").read_text().splitlines()
             if row.startswith("transfer_file = ")]
    shells, rev = np.unique(k,return_inverse=True)
    vfact = 241.915681768 if b=="q" else 561.248552588
    velocity = vfact*spline(np.loadtxt(file),11,shells)[rev]*np.sqrt(3.02318319258e-11*k**.965)/k
    return np.cross(amp,wave/k[:,None])*velocity[:,None]*PROPER, bound*k**2*abs(velocity)*PROPER


if __name__=="__main__":
    with open("inner.csv") as f:
        old = {r["target"]:r for r in csv.DictReader(f) if r["selection"]=="full"}
    n2 = M[:,None,None]**2+M[None,:,None]**2+M[None,None,:]**2
    idx = np.where((n2 < 64**2)&(n2 >= (L*.01/(2*np.pi))**2))
    integers = np.column_stack([M[s] for s in idx])
    wave = integers*(2*np.pi/L)
    k = np.sqrt(n2[idx])*(2*np.pi/L)
    assert k.min()>=BAND[0] and k.max()<BAND[1]
    rows = []
    for key in ("g434","g451","g470"):
        fields = [measure(key,b,wave,k,idx,old[key]) for b in "ql"]
        for size in (50,100,200,400,800,1600):
            use = (integers%(L//size)==0).all(axis=1)
            if size==50:
                assert use.sum()==26
            volume = (2*np.pi/size)**3
            row = dict(target=key,box_mpc_h=size,modes=int(use.sum()))
            for b,(y,e) in zip("ql",fields,strict=True):
                j = float(old[key][b+b+"_j"])
                rms = np.sqrt(np.sum(abs(y[use])**2)*volume)
                err = np.sqrt(np.sum(e[use]**2)*volume)
                assert rms > err > 0
                row.update({b+"_rms":rms,b+"_bound":err,b+"_ratio":rms/j})
            row["correlation"] = (np.vdot(fields[0][0][use],fields[1][0][use]).real
                                  *volume/(row["q_rms"]*row["l_rms"]))
            assert abs(row["correlation"])<=1
            rows.append(row)
            print(key,size,row["modes"],*(f"{v:.6g}" for v in list(row.values())[3:]),flush=True)
    with open("lattice.csv","x",newline="") as f:
        table = csv.DictWriter(f,rows[0],lineterminator="\n")
        table.writeheader()
        table.writerows(rows)
