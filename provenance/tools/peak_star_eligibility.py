"""Replay deterministic non-virial stellar cuts before stochastic sampling."""
import json
from pathlib import Path
import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import verify_nested_mesh
from ramses_snapshot_units import MSUN_G

MH,KB,RHOC,X = 1.660539e-24,1.380649e-16,1.88e-29,.76
NAMES = ("mass","px","py","pz","total_energy","metals","tracer")


def restrict(u):
    assert u.ndim==2 and u.shape[1]==7 and len(u)%8==0
    return u.reshape(-1,8,7).mean(axis=1)


def cuts(u, density, temp):
    rho = u[:,0]
    assert np.isfinite(u).all() and (rho>0).all()
    internal = u[:,4]/rho - .5*np.square(u[:,1:4]/rho[:,None]).sum(axis=1)
    assert (internal>0).all()
    t = internal*temp
    tag = u[:,6]/rho > .5
    dense = rho > density
    cold = t <= 2e4
    return t, dict(tagged=tag, dense=tag&dense, cool=tag&cold, eligible=tag&dense&cold)


def sink_gas(u,level,om,a,gamma,nh,smallc):
    # kjhan_make_sink tests gas and stellar densities against n_star, not nISM.
    d=u[:,0]
    internal=u[:,4]/d - .5*np.square(u[:,1:4]/d[:,None]).sum(axis=1)
    factor=3*om*a/(8*np.pi)
    pressure=np.maximum(internal*(gamma-1),smallc**2)
    jeans=pressure*np.pi/(4*2.**(-level))**2/factor
    tagged=u[:,6]>.5*d
    return {"sink_density":tagged&(d>=1./nh),"sink_jeans":tagged&(d>=jeans),
            "sink_both_gas":tagged&(d>=1./nh)&(d>=jeans)}


def test():
    u = np.zeros((8,7))
    u[:,0] = [1,2,2,2,2,2,2,2]
    u[:,4] = 2e4*u[:,0]
    u[1,4] += 1
    u[:,5] = .02*u[:,0]
    u[:,6] = u[:,0]
    u[2,6] *= .5
    _,flags = cuts(u,1.,1.)
    np.testing.assert_array_equal(flags["eligible"],np.arange(8)>=3)
    # Use gas exactly at and below the density threshold. Increasing the
    # level by one multiplies the Jeans threshold by four at fixed state.
    trial=u.copy()
    trial[:,4]=trial[:,0]*(1.5*3/(8*np.pi)*(4*2.**-14)**2/np.pi)
    assert sink_gas(trial,14,1.,1.,2.,.5,1e-10)["sink_density"].sum()==6
    assert sink_gas(trial,14,1.,1.,2.,.5,1e-10)["sink_jeans"].sum()==6
    assert not sink_gas(trial,15,1.,1.,2.,.5,1e-10)["sink_jeans"].any()
    u[:,1] = [1,-1]*4
    v = restrict(u)
    np.testing.assert_allclose(v.sum(0)*8,u.sum(0),atol=0,rtol=1e-14)
    assert not cuts(v,1.,1.)[1]["eligible"][0]
    assert v[0,1]==0 and v[0,4]/v[0,0]>2e4


def scan(branch):
    root=Path(branch)
    cfg={k.strip():v.strip() for line in (root/"effective.nml").read_text().splitlines()
         if line.count("=")==1 for k,v in [line.split("=")]}
    q=branch=="q"
    assert cfg["rar_composite_birth" if q else "rar_adaptive_birth"]==".true."
    assert cfg["sf_virial"]==".false." and cfg["metal"]==".true."
    assert int(cfg["rar_birth_level"])==14 and float(cfg["rar_birth_cut"])==.5
    assert int(cfg["levelmax"])==(14 if q else 15)
    val=lambda k:float(cfg[k].replace("d","e"))
    assert val("T2_star")==0 and val("n_star")==1 and val("del_star")==200
    path=root/"output_00001"
    meta={k.strip():v.strip() for line in (path/"info_00001.txt").read_text().splitlines()
          if line.count("=")==1 for k,v in [line.split("=")]}
    a,h,ob,om,dens,length,time=[float(meta[k]) for k in ("aexp","H0","omega_b","omega_m","unit_d","unit_l","unit_t")]
    np.testing.assert_allclose([a,ob,om,dens],[.01007596192292711,val("omega_b"),val("omega_m"),om*RHOC*(h/100)**2/a**3],rtol=1e-7,atol=0)
    assert val("eps_star")>0 and cfg["create_sinks"]==".true."
    smallc=float(cfg.get("smallc","1.d-10").replace("d","e"))
    nh=dens*X/MH
    threshold=max(val("n_star"),val("del_star")*ob*RHOC*(h/100)**2/a**3*X/MH)
    temp=(val("gamma")-1)*MH/KB*(length/time)**2
    out=dict(a=a,threshold_nH=threshold)
    moments={}
    with h5py.File(path/"data_00001.h5") as f:
        np.testing.assert_allclose(f["header"].attrs["aexp"],a,rtol=1e-12,atol=0)
        finer="level_15" in f["amr"] and len(f["amr/level_15/xg_1"])>0
        assert not (q and finer)
        if finer:
            verify_nested_mesh(f,15)
        out["refined_octets"]=0
        for level in ([14,15] if finer else [14]):
            name=f"level_{level}"
            flags=f["amr"][name]["son_flag"]
            u=f["hydro"][name]
            mass=dens*length**3/MSUN_G/8**level
            parents=0
            for start in range(0,len(flags),262144):
                sl=slice(start,start+262144)
                sons=flags[sl]
                assert np.isin(sons,(0,1)).all()
                parents+=np.count_nonzero(sons)
                vals=np.column_stack([u[f"uold_{k}"][sl] for k in (1,2,3,4,5,6,19 if q else 18)])
                leaves=vals[sons==0]
                if not len(leaves):continue
                if level==15:
                    assert len(leaves)==len(sons)
                    out["refined_octets"]+=len(leaves)//8
                for state,data,weight in [("native",leaves,mass),("L14",leaves if level==14 else restrict(leaves),mass if level==14 else 8*mass)]:
                    t,groups=cuts(data,threshold/nh,temp)
                    groups.update(sink_gas(data,level if state=="native" else 14,om,a,val("gamma"),nh,smallc))
                    entry=out.setdefault(state,dict(cells=0,max_nH=0.,max_T_over_mu=0.))
                    entry["cells"]+=len(data)
                    entry["max_nH"]=max(entry["max_nH"],float(data[:,0].max()*nh))
                    entry["max_T_over_mu"]=max(entry["max_T_over_mu"],float(t.max()))
                    for key,sel in groups.items():
                        d=entry.setdefault(key,dict(count=0,mass_msun=0.))
                        d["count"]+=int(sel.sum())
                        d["mass_msun"]+=float(data[sel,0].sum()*weight)
                    m=moments.setdefault(state,np.zeros((2,7)))
                    m[0]+=data.sum(0)*weight
                    m[1]+=abs(data).sum(0)*weight
            if level==14:expected=parents
            else:assert not parents
        assert expected==out["refined_octets"]
    err=abs(moments["native"][0]-moments["L14"][0])
    scale=moments["native"][1]
    assert np.all(err<=1e-10*scale)
    out["scaled_conservation_error"]=dict(zip(NAMES,np.divide(err,scale,out=np.zeros_like(err),where=scale>0).tolist()))
    assert out["native"]["cells"]-out["L14"]["cells"]==7*expected
    assert out["native"]["tagged"]["count"]>0
    return out


test()
results={b:scan(b) for b in ("q","l")}
np.testing.assert_allclose(results["q"]["a"],results["l"]["a"],rtol=1e-12,atol=0)
if Path("overlap.json").exists():
    pilot=json.loads(Path("overlap.json").read_text())["intersection"]
    for branch,col in (("q","q_cells"),("l","lcdm_cells")):
        assert results[branch]["native"]["tagged"]["count"]==pilot[col]
print(json.dumps(results,indent=2,allow_nan=False))
