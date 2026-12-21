"""Instantaneous angular momentum terms on the six fixed z ~ 49 controls."""
import csv
import json
from pathlib import Path
import re
import sys
sys.path.insert(0, str(Path.cwd()))
import h5py
import numpy as np
from scipy.fft import rfftn, irfftn
from zoom_spin_evolved import CHILD, EPOCH, N, kernel, grid_parent_coordinates
from peak_l13_matter import cic
from ramses_snapshot_units import physical_units, M_PER_KPC

MYR = 31557600e6
norm = np.linalg.norm


def gradient(f,i,order):
    pair = np.roll(f,-1,i)-np.roll(f,1,i)
    if order == 2:
        return (N/2)*pair
    assert order == 4
    return (N/12)*(8*pair-np.roll(f,-2,i)+np.roll(f,2,i))


def cdm_force(h, rho, meta, root):
    # The LCDM checkpoint precedes the Poisson solve. Deposit the current
    # particle positions and validate against the next logged potential energy.
    info = meta["saved"]
    dm = np.zeros_like(rho)
    p = h["particles"]
    assert p["mass"].size==N**3==meta["particles"]
    for i in range(0,N**3,131072):
        sl = slice(i,i+131072)
        np.testing.assert_allclose(p["mass"][sl],meta["cdm_mass"]/N**3,atol=0,rtol=1e-8)
        pos = np.column_stack([p[f"x_{k}"][sl] for k in (1,2,3)])
        assert pos.min()>=0 and pos.max()<=1
        cic(dm,pos*N-.5)
    np.testing.assert_allclose(dm.mean(),1.,atol=1e-13,rtol=0.)
    fac = info["aexp"]*info["omega_m"]
    rhs = 1.5*fac*((dm-1)*meta["cdm_mass"]+(rho-rho.mean()))
    axis = -4*N**2*np.sin(np.pi*np.arange(N)/N)**2
    lap = axis[:,None,None]+axis[None,:,None]+axis[None,None,:N//2+1]
    lap[0,0,0] = 1
    k = rfftn(rhs)/lap
    k[0,0,0] = 0
    phi = irfftn(k)
    err = sum(np.roll(phi,1,i)+np.roll(phi,-1,i)-2*phi for i in range(3))*N**2-rhs
    assert norm(err.ravel()) < 1e-9*norm(rhs.ravel())
    f = [-gradient(phi,i,4) for i in range(3)]
    energy = -sum(np.mean(x*x) for x in f)/(3*fac)
    text = (root/"rank_0.log").read_text()
    assert text.index("HDF5 output:") < text.rindex("FFT direct solve DONE") < text.rindex("Main step=")
    log = dict(re.findall(r"Main step=\s*(\d+).*?epot=\s*(\S+)",text))
    ref = float(log[str(meta["steps"])])
    print(root,"energy",energy,ref,flush=True)
    assert abs(energy-ref) < .5*10**(np.floor(np.log10(abs(ref)))-2)
    return f


def load(root):
    p = root/"output_00001/data_00001.h5"
    m = json.loads((root/"summary.json").read_text())
    saved = m["saved"]
    np.testing.assert_allclose(saved["aexp"],EPOCH,atol=0,rtol=1e-10)
    u = physical_units(p,saved["aexp"],saved["boxlen_ini"],saved["h0"],saved["omega_m"])
    unit_j = EPOCH*1000/.6736*(u.box_kpc*M_PER_KPC/u.time_seconds/1000)
    with h5py.File(p) as h:
        a = h["amr/level_8"]
        assert not a["son_flag"][:].any()
        parent = grid_parent_coordinates(np.column_stack([a[f"xg_{i}"][:] for i in (1,2,3)]),8)
        idx = np.ravel_multi_index((2*parent[:,None,:]+CHILD).reshape(-1,3).T,(N,)*3)
        assert np.all(np.bincount(idx,minlength=N**3)==1)
        def field(name):
            data = np.empty((N,)*3)
            data.ravel()[idx] = h[name][:]
            assert np.isfinite(data).all()
            return data
        rho,*mom,etot = [field(f"hydro/level_8/uold_{i}") for i in range(1,6)]
        assert rho.min()>0
        np.testing.assert_allclose(rho.mean(),saved["gas_mass_code"],rtol=1e-11)
        pressure = (2/3)*(etot-.5*sum(x*x for x in mom)/rho)
        print(root,"min pressure",pressure.min(),flush=True)
        assert pressure.min()>0
        del etot
        if root.name=="l":
            force = cdm_force(h,rho,m,root)
        else:
            assert m["stars"]==m["sinks"]==0
            force = [field(f"gravity/level_8/f_{i}") for i in (1,2,3)]
            np.testing.assert_allclose(np.sqrt(sum(np.mean(x*x) for x in force)),m["final_rms_force"],rtol=1e-9,atol=0)
    return rho, mom, pressure, force, unit_j, MYR/u.time_seconds


def integrate(fields,points,window):
    keys,w = window
    result = np.zeros((len(points),4,4))
    for i in range(0,len(points),256):
        sl = slice(i,i+256)
        idx = tuple(((points[sl,None,:]+keys)%N).transpose(2,0,1))
        for j,f in enumerate(fields):
            if f is not None:
                result[sl,j] = f[idx]@w
    return result


def cross(z):
    return np.column_stack([z[:,3,2]-z[:,2,3],z[:,1,3]-z[:,3,1],z[:,2,1]-z[:,1,2]])


def spin(z):
    v = z/z[:,0:1,0:1]
    return cross(v)-np.cross(v[:,0,1:],v[:,1:,0])


def derivative(z,d):
    # Differentiate each mass-normalized moment, including the changing centre.
    v = z/z[:,0:1,0:1]
    u = (d-v*d[:,0:1,0:1])/z[:,0:1,0:1]
    return cross(u)-np.cross(u[:,0,1:],v[:,1:,0])-np.cross(v[:,0,1:],u[:,1:,0])


def tests():
    rng = np.random.default_rng(20261222)
    z = rng.normal(size=(32,4,4))
    z[:,0,0] = 1
    d = rng.normal(size=z.shape)
    h = 1.e-5
    np.testing.assert_allclose(derivative(z,d),(spin(z+h*d)-spin(z-h*d))/(2*h),rtol=2e-8,atol=1e-8)
    d = np.zeros_like(z)
    d[:,1:] = z[:,0:1]*np.array([1.,2.,3.])[None,:,None]
    np.testing.assert_allclose(derivative(z,d),0,atol=2e-14)
    # Two unit masses at +/- x with forces +/- y have positive unit z torque.
    z = np.zeros((1,4,4))
    z[:,0,0] = 2
    d = np.zeros_like(z)
    d[:,2,1] = 2
    np.testing.assert_array_equal(derivative(z,d),[[0,0,1]])
    phi = np.sin(np.arange(N)*2*np.pi/N)
    for order in (2,4):
        np.testing.assert_allclose(gradient(phi,0,order),2*np.pi*np.cos(np.arange(N)*2*np.pi/N),atol=.001)


def evaluate(root,ref,windows):
    rho,m,p,g,unit,clock = load(root)
    points = ref["points"]
    def project(fields):
        return {key:integrate(fields,points,window) for key,window in windows.items()}
    base = project([rho,*m])
    rates = {}
    def add(name,fields):
        integrated = project(fields)
        rates[name] = {key:derivative(base[key],d)*unit*clock for key,d in integrated.items()}
    j = {}
    for key,z in base.items():
        j[key] = spin(z)*unit
        original = ref[f"{key}_1_{root.parent.name}_{root.name}_final"]
        np.testing.assert_allclose(j[key],original,atol=2e-9,rtol=1e-10)
    add("gravity",[None]+[rho*x for x in g])
    del g
    for order in (2,4):
        def divergence(v):
            return -sum(gradient(x,i,order) for i,x in enumerate(v))
        add("adv"+str(order),[divergence(m)]+[divergence([v*x/rho for x in m]) for v in m])
        add("p"+str(order),[None]+[-gradient(p,i,order) for i in range(3)])
    return dict(j=j,**rates)


def rms(a):
    return norm(a)/np.sqrt(len(a))


def dot(a,b):
    return np.mean(np.sum(a*b,axis=1))


def summary(b,key,t):
    j = t["j"]
    total = t["gravity"]+t["adv4"]+t["p4"]
    r = dict(model=b,shape=key,j=rms(j),rate=rms(total),net=dot(j,total))
    for name,v in t.items():
        if name=="j":
            continue
        r[name+"_rms"] = rms(v)
        r[name+"_proj"] = dot(j,v)
    r["hydro_disagreement"] = rms(t["adv4"]+t["p4"]-t["adv2"]-t["p2"])/rms(total)
    np.testing.assert_allclose(r["net"],sum(r[k+"_proj"] for k in ("gravity","adv4","p4")),rtol=1e-12)
    return r


if __name__=="__main__":
    tests()
    windows = {s:kernel(s,1) for s in ("g434","g451","g470")}
    fields = {}
    rows = []
    with np.load("sites.npz",allow_pickle=False) as ref:
        for case in ("full","cut"):
            for b in ("q","n","l"):
                parts = evaluate(Path(case,b),ref,windows)
                for name,block in parts.items():
                    for key,data in block.items():
                        fields[case,b,key,name] = data
                for key in windows:
                    row = summary(b,key,{name:block[key] for name,block in parts.items()})
                    rows.append(dict(case=case,**row))
                    print(case,b,key,"gravity adv p grid",*(f"{row[k]:.6g}" for k in
                          ("gravity_proj","adv4_proj","p4_proj","hydro_disagreement")),flush=True)
            for key in windows:
                rows.append(dict(case=case,**summary("q-n",key,
                      {n:fields[case,"q",key,n]-fields[case,"n",key,n] for n in parts})))
    with open("torques.csv","x",newline="") as f:
        w = csv.DictWriter(f,rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    np.savez("rates.npz",**{"_".join(k):v for k,v in fields.items()})
