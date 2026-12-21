"""Add phase-matched GR density and velocity waves to the traced z=99 gas only."""
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.fft import fftn
from lcdm_g434_trace_density import grid, traced
from qumond_parent_spectra import spline
from zoom_inner_spin import selections, angle

BOX = 800
DK = 2*np.pi/BOX
UNIT = 10/.6736  # proper kpc per comoving Mpc/h at z=99
DX = 25/256
M = np.arange(-31, 32)
N2 = M[:, None, None]**2+M[None, :, None]**2+M[None, None, :]**2
USE = (N2 >= (.01/DK)**2) & (N2 < 32**2)
K = DK*np.sqrt(N2[USE])
assert len(K) == 137052
KV = DK*np.column_stack([M[i] for i in np.where(USE)])
DRAWS = 32
ORDERS = (8, 11)
norm = np.linalg.norm


def white(i):
    rng = np.random.Generator(np.random.PCG64([20261222, 800, i]))
    noise = fftn(rng.standard_normal((64,)*3), norm="ortho")[np.ix_(M,M,M)]
    np.testing.assert_allclose(noise, noise[::-1,::-1,::-1].conj(), atol=1e-13, rtol=0)
    return noise[USE]


def transfer(seed, b):
    filename, = [line.split(" = ")[1] for line in (seed/b/"music.conf").read_text().splitlines()
                 if line.startswith("transfer_file = ")]
    table = np.loadtxt(filename)
    F = {"q":241.915681768, "l":561.248552588}[b]
    amp = np.sqrt(3.02318319258e-11*DK**3*K**.965)
    vel = 1j*F*spline(table, 11, K)*amp/K**2
    return np.column_stack([spline(table,2,K)*amp, KV*vel[:,None]])


def geom(cells, shift, n):
    # One continuous image for each trace. Put its geometric box midpoint
    # in the original [0,25)^3 tile, without wrapping individual cells.
    low, high = cells.min(0), cells.max(0)+1
    mid = .5*(low+high)
    half = .5*(high-low)
    anchor = (mid-shift)%256*DX
    nodes = np.cos(np.arange(n)*np.pi/(n-1))
    xyz = np.stack(np.meshgrid(nodes,nodes,nodes,indexing="ij"),-1).reshape(-1,3)*half*DX
    phase = [np.exp(1j*DK*np.outer(anchor[i]+nodes*half[i]*DX,M)) for i in range(3)]
    dmax = (half*DX).max()*abs(np.diff(nodes)).max()
    return mid,half,nodes,anchor,xyz,phase,dmax


def weights(q, nodes):
    # Cardinal polynomials on Chebyshev–Lobatto nodes, including any exact hits.
    n = len(nodes)
    a = np.polynomial.chebyshev.chebvander(q.ravel(), n-1)
    b = np.polynomial.chebyshev.chebvander(nodes, n-1)
    w = (a @ np.linalg.inv(b)).reshape(*q.shape,n)
    np.testing.assert_allclose(w.sum(axis=-1),1.,rtol=0,atol=1e-13)
    np.testing.assert_allclose(w@nodes,q,rtol=0,atol=1e-13)
    return w


def collect(cells, shift, subsets, seed, b):
    geos = [geom(cells, shift, n) for n in ORDERS]
    output = [np.zeros((len(subsets),n**3,8)) for n in ORDERS]
    om = .315 if b=="l" else .0493017
    path = seed/b/"ics/level_012"
    mask, off = grid(path/"ic_refmap",99,omega_m=om)
    fields = []
    for name in ("ic_deltab","ic_velbx","ic_velby","ic_velbz"):
        a, coord = grid(path/name,99,omega_m=om)
        np.testing.assert_array_equal(coord,off)
        fields.append(a)
    rho_min = np.inf
    for first in range(0,len(cells),16):
        sl = slice(first,first+16)
        block = cells[sl]
        size = len(block)
        d,*vel = [traced(mask,f,off,block) for f in fields]
        rho = 1+d
        rho_min = min(rho_min,rho.min())
        v = np.stack(vel,axis=-1)
        samples = np.concatenate([np.ones_like(d[...,None]),rho[...,None],v,v*rho[...,None]],axis=-1)
        # Input sequence is z,y,x. Move each axis behind the other two on contraction.
        for geo, result in zip(geos,output,strict=True):
            mid,half,nodes = geo[:3]
            u = (block[:,:,None]+(np.arange(16)+.5)/16-mid[None,:,None])/half[None,:,None]
            w = weights(u,nodes)
            t = samples.reshape(size,16,16,16,8)
            for axis in (2,1,0):
                shape = t.shape
                p = w[:,axis].transpose(0,2,1) @ t.reshape(size,16,-1)
                t = np.moveaxis(p.reshape(size,len(nodes),*shape[2:]),1,3)
            t = t.transpose(0,3,2,1,4).reshape(size,-1,8)
            for j, pick in enumerate(subsets):
                result[j] += t[pick[sl]].sum(axis=0)
    for result in output:
        for s,p in zip(result,subsets,strict=True):
            np.testing.assert_allclose(s[:,0].sum(),4096*p.sum(),rtol=1e-12)
    return geos, output, rho_min


def synthesize(geo, coeff, verify):
    anchor, xyz, phase, dmax = geo[3:]
    t = np.zeros((len(M),)*3+(4,),complex)
    t[USE] = coeff
    for p in phase:
        t = np.moveaxis((p@t.reshape(len(M),-1)).reshape(len(p),*t.shape[1:]),0,2)
    assert abs(t.imag).max()<1e-10
    y = t.real.reshape(-1,4)
    if verify:
        sample = [0,5,len(y)//5,len(y)//2,-1]
        direct = np.exp(1j*((xyz[sample]+anchor)@KV.T))@coeff
        np.testing.assert_allclose(y[sample],direct,atol=1e-11,rtol=1e-10)
    # Trilinear interpolation error on each interval is bounded by the sum
    # of the second partial derivative suprema times max spacing squared/8.
    limit = abs(y[:,0]).max()+dmax**2/8*np.dot(K**2,abs(coeff[:,0]))
    return y, limit


def moment(x, data, wave, sd, sv):
    count,rho = data[:,:2].T
    d,v = wave[:,0],wave[:,1:]
    mass = rho+sd*d*count
    momentum = data[:,5:8]+sd*d[:,None]*data[:,2:5]+sv*mass[:,None]*v
    total = mass.sum()
    centre = mass@x/total
    j = np.cross(x-centre,momentum).sum(0)/total*UNIT
    return j,total/rho.sum()


def check_variance(x, data, phase, tf, ref, b):
    # The adjoint of the interpolation gives the independent variance
    # prediction for the perturbation with mass weighting held fixed.
    m = data[:,1]/data[:,1].sum()
    t = ((x-m@x)*m[:,None]).reshape(*([len(phase[0])]*3),3)
    for p in phase:
        t = np.moveaxis((p.T@t.reshape(len(p),-1)).reshape(len(M),*t.shape[1:]),0,2)
    rms = norm(np.cross(t[USE],tf[:,1:]))*UNIT
    assert abs(rms-float(ref[b+"_rms"])) < float(ref[b+"_bound"])+1e-9
    return rms


def experiment(key, b, reference, lattice):
    info = json.loads(Path(key+".json").read_text())
    path = Path(info["seed"])
    with gzip.open(key+".csv.gz","rt") as f:
        rows = list(csv.DictReader(f))
    cells = np.array([[int(r["zoom_i"+a]) for a in "xyz"] for r in rows])
    ids = np.array([int(r["parent_dm_id"]) for r in rows])
    shift = np.array(info["shift_xyz"])
    raw = np.array([[int(r["i"+a]) for a in "xyz"] for r in rows])
    np.testing.assert_array_equal((cells-shift)%256,raw)
    assert (np.ptp(cells,axis=0)<128).all()
    masks = selections(int(key[1:]),ids)
    names = ("full","intersection")
    geos, tables, low = collect(cells,shift,[masks[s] for s in names],path,b)
    tf = transfer(path,b)
    base = {}
    for name in names:
        old = reference[key,name]
        base[name] = np.array([float(old[b+b+"_j"+a]) for a in "xyz"])
    rms = check_variance(geos[-1][4],tables[-1][0],geos[-1][5],tf,lattice[key],b)
    print(key,b,"anchor",geos[-1][3],"rms",rms,"min_rho",low,flush=True)
    for draw in range(DRAWS):
        coeff = tf*white(draw)[:,None]
        results = []
        for geo, table in zip(geos,tables,strict=True):
            s, limit = synthesize(geo,coeff,draw==0)
            assert low>limit
            for name,t in zip(names,table,strict=True):
                j0 = base[name]
                if draw==0:
                    np.testing.assert_allclose(moment(geo[4],t,s,0,0)[0],j0,atol=1e-10,rtol=1e-10)
                for sign in (-1,1):
                    j,mass = moment(geo[4],t,s,sign,sign)
                    jv,_ = moment(geo[4],t,s,0,sign)
                    jd,_ = moment(geo[4],t,s,sign,0)
                    results.append(dict(target=key,model=b,selection=name,draw=draw,sign=sign,
                        j0=norm(j0),j=norm(j),jx=j[0],jy=j[1],jz=j[2],mass_ratio=mass,
                        j_over_initial=norm(j)/norm(j0),angle_deg=angle(j,j0),
                        shift=norm(j-j0),velocity_shift=norm(jv-j0),density_shift=norm(jd-j0),
                        joint_minus_velocity=norm(j-jv),min_density_bound=low-limit))
        for a,c in zip(results[:4],results[4:],strict=True):
            assert all(a[k]==c[k] for k in ("target","model","selection","draw","sign"))
            err = norm([a[k]-c[k] for k in ("jx","jy","jz")])
            c["order_error"] = err
            assert err<1e-5*max(1,norm(base[c["selection"]])) and abs(a["mass_ratio"]-c["mass_ratio"])<1e-9, (a,c)
            yield c

def summarize(data):
    for key in ("g434","g451","g470"):
        for selection in ("full","intersection"):
            rows = [r for r in data if r["target"]==key and r["selection"]==selection]
            def col(b,k):
                return np.array([r[k] for r in rows if r["model"]==b])
            def stats(x):
                return np.quantile(x,[.16,.5,.84]).tolist()
            def rms(x):
                return np.sqrt(np.mean(x**2))
            np.testing.assert_array_equal(col("q","draw"),col("l","draw"))
            np.testing.assert_array_equal(col("q","sign"),col("l","sign"))
            ratio = col("q","j")/col("l","j")
            old = col("q","j0")[0]/col("l","j0")[0]
            print(key,selection,"Q/L",old,stats(ratio),"larger",int((ratio>old).sum()),"over unity",int((ratio>1).sum()))
            for b in "ql":
                c = lambda k: col(b,k)
                print(b,"j/j0",stats(c("j_over_initial")),"angle",stats(c("angle_deg")),
                      "delta_j_rms",rms(c("shift")),"density_weight_effect",rms(c("joint_minus_velocity"))/rms(c("shift")),
                      "mass",min(c("mass_ratio")),max(c("mass_ratio")),
                      "order_error",max(c("order_error")),"rho_bound",min(c("min_density_bound")))


if __name__=="__main__":
    with open("inner.csv") as f:
        original = {(r["target"],r["selection"]):r for r in csv.DictReader(f)}
    with open("lattice.csv") as f:
        control = {r["target"]:r for r in csv.DictReader(f) if int(r["box_mpc_h"])==BOX}
    data = [r for key in ("g434","g451","g470") for b in "ql" for r in experiment(key,b,original,control)]
    assert len(data)==3*2*2*DRAWS*2
    summarize(data)
    with open("pairs.csv","x",newline="") as f:
        out = csv.DictWriter(f, data[0], lineterminator="\n")
        out.writeheader()
        out.writerows(data)
