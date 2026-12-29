"""Finite-aperture Newtonian tides in the G451 zoom at fixed comoving sites."""
from pathlib import Path
import numpy as np
import g451_env as env
from g451_envnext import read_table

I = np.eye(3)
STENCIL = {tuple(p):i for i,p in enumerate(env.A)}
MYR = 31557600.*1.e6


def symmetric_tracefree(m):
    return (m+m.T)*.5-I*(np.trace(m)/3.)


def fit(field, coord):
    centre = field.mean(0)
    values = field-centre
    grad = np.linalg.lstsq(coord,values,rcond=None)[0].T
    stf = symmetric_tracefree(grad)
    shear = coord@stf.T
    iso = coord*(np.trace(grad)/3.)
    skew = coord@((grad-grad.T)*.5).T
    residual = values-(shear+iso+skew)
    rms = lambda a:float(np.sqrt(np.mean(np.sum(a*a,axis=1))))
    sig = [rms(a) for a in (values,shear,iso,skew,residual)]
    np.testing.assert_allclose(np.dot(sig[1:],sig[1:]),sig[0]**2,atol=1.e-27,rtol=1.e-10)
    step = coord[STENCIL[(1,0,0)],0]
    derivative = np.column_stack([(field[STENCIL[tuple(d)]]-field[STENCIL[tuple(-d)]])/(2*step)
                                  for d in I.astype(int)])
    np.testing.assert_allclose(derivative,derivative.T,atol=1.e-12,rtol=1.e-9)
    return stf,sig,symmetric_tracefree(derivative)


def test():
    x = env.A.astype(float)
    m = np.array([[1.,-.5,.25],[-.5,2.,0.],[.25,0.,-3.]])
    y = x@(m+.3*I)+[4.,5.,1.]
    a,s,b = fit(y,x)
    np.testing.assert_allclose([a,b],[m,m],atol=1.e-13)
    assert s[2]>0 and max(s[3:])<1.e-13
    _,u,_ = fit(y+[3.,1.,-9.],x)
    np.testing.assert_allclose(s,u,atol=1.e-13)


def measure(row,pos,H,ext,inner):
    dx = pos[STENCIL[(1,0,0)],0]
    x = pos/dx
    np.testing.assert_allclose(x,env.A,rtol=1.e-13)
    stf,s,centre = fit(ext,x)
    inside,_,_ = fit(inner,x)
    whole,_,_ = fit(inner+ext,x)
    np.testing.assert_allclose(stf+inside,whole,atol=1.e-13)
    np.testing.assert_allclose(s[0],row["rms_ext"],rtol=1.e-11)
    assert s[1]>0 and row["rms_int"]>0 and H>0
    unit = env.A0/dx
    eig,axes = np.linalg.eigh(stf*unit/H**2)
    assert eig[0]<0<eig[2]
    vec = ext.mean(0)/row["strength"]
    vals = dict(shear_rms_a0=s[1],isotropic_rms_a0=s[2],skew_rms_a0=s[3],nonlinear_rms_a0=s[4],
                shear_variance_fraction=(s[1]/s[0])**2,shear_over_bulk=s[1]/row["strength"],
                shear_over_internal_rms=s[1]/row["rms_int"],
                after_shear_over_internal_rms=np.linalg.norm(s[2:])/row["rms_int"],
                centre_vs_fit=np.linalg.norm(centre-stf)/np.linalg.norm(stf),
                min_H2=eig[0],mid_H2=eig[1],max_H2=eig[2],
                tidal_norm_Myr2=np.linalg.norm(stf)*unit*MYR**2,
                aligned_H2=vec@stf@vec*unit/H**2,
                abs_cos_stretch=abs(vec@axes[:,2]))
    for i,j in zip(*np.triu_indices(3)):
        vals["T"+"xyz"[i]+"xyz"[j]+"_Myr2"] = stf[i,j]*unit*MYR**2
    assert np.isfinite(list(vals.values())).all()
    return dict(row,**vals)


def main():
    test()
    old = read_table("previous.csv")
    centres = {k:np.array(v) for k,v in env.read("archive.json")["centres"].items()}
    references = env.read("expansion.json")
    references["forces"] = env.read("mode_forces.json")
    ops = env.kernels()
    rows,checks,history = [],[],[]
    def observer(*args):
        history.append(measure(*args))
    for line in Path("snapshots.txt").read_text().splitlines():
        stage,l,q = line.split()
        for model,p in (("l",l),("q",q)):
            if p=="q_only":
                assert model=="l" and stage=="step621"
                continue
            env.sample(stage,model,Path(p),centres,ops,references,rows,checks,observe=observer)
    assert len(rows)==len(history)==len(old)==210 and len(checks)==30
    for row,prev in zip(rows,old,strict=True):
        assert row.keys()==prev.keys()
        for key,value in row.items():
            if isinstance(value,str):
                assert value==prev[key]
            else:
                np.testing.assert_allclose(value,prev[key],atol=1.e-13,rtol=1.e-10)
    env.write("tides.csv",history)
    env.write("checks.csv",checks)
    for h in history:
        if h["site"] in ("451","q_parent") and h["stage"] in ("extend","step621") and h["cut_cells"]==8:
            print(*(h[k] for k in ("stage","model","source","site","shear_variance_fraction",
                "shear_over_internal_rms","after_shear_over_internal_rms","centre_vs_fit")),flush=True)


if __name__=="__main__":
    main()
