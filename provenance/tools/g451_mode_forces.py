"""Vary the density source in a static periodic QUMOND solve on the G451 base grid."""
from pathlib import Path
import json

import h5py
import numpy as np

from g451_birth_conditions import fields
from g451_expansion import N, SHAPE, dilation, fundamental, read, regions, restrict
from peak_uniform_force import forces
from ramses_snapshot_units import M_PER_KPC, physical_units
from zoom_paired_ages import read_info


def split(density):
    field = density-density.mean()
    coeff,var,power = fundamental(field)
    phase = np.exp((2j*np.pi/len(field))*np.arange(len(field)))
    a,b,c = 2*(coeff[:,None]*phase).real
    first = a[:,None,None]+b[None,:,None]+c[None,None,:]
    rest = field-first
    np.testing.assert_allclose(first.var(),power,rtol=1.e-11,atol=0)
    _,other,leak = fundamental(rest)
    assert leak < var*1.e-22
    np.testing.assert_allclose(other+power,var,rtol=1.e-11,atol=0)
    return {"full":field,"without":rest,"only":first},power/var


def projection(r, g, mass, expansion):
    """Positive for inward peculiar gravity. SI units throughout."""
    w = mass/mass.sum()
    dr = r-w@r
    bulk = w@g
    dg = g-bulk
    inertia = w@(dr**2).sum(axis=1)
    rate = -float(w@(dr*dg).sum(axis=1))/(expansion**2*inertia)
    return dict(inward=rate, bulk_m_s2=bulk.tolist(), rms_radius_m=float(np.sqrt(inertia)),
                rms_relative_m_s2=float(np.sqrt(w@(dg**2).sum(axis=1))))


def checks():
    # In plane symmetry the algebraic relation holds on the discrete faces
    # up to the periodic constant. Offset the wave to avoid zero face gradients.
    n,a0 = 32,.07
    ang = 2*np.pi*(np.arange(n)+.63)/n
    wave = np.broadcast_to(np.cos(ang)[:,None,None], (n,)*3)
    new,q,_,_ = forces(wave,a0)
    face = -np.sin(ang+np.pi/n)/(2*n*np.sin(np.pi/n))
    boosted = (.5+np.sqrt(.25+a0/np.abs(face)))*face
    for numerical, exact in ((new,face),(q,boosted)):
        cell = .5*(exact+np.roll(exact,1))-exact.mean()
        np.testing.assert_allclose(numerical[0],np.broadcast_to(cell[:,None,None],wave.shape),
                                   rtol=1e-11,atol=1e-13)
        assert np.abs(numerical[1:]).max()<1.e-12
    # The split removes only k of length one, leaving the diagonal mode.
    mix = np.cos(ang[:,None,None]+ang[None,:,None])+.25*np.cos(2*ang[None,None,:])
    pieces,_ = split(3.+wave+mix)
    np.testing.assert_allclose(pieces["without"],mix,rtol=0,atol=1.e-13)
    r = np.array([[2.,1.,1.],[3.,4.,2.],[8.,0.,0.]])
    g = -6.*r+np.array([3.,7.,5.])
    np.testing.assert_allclose(projection(r,g,np.array([1.,2.,4.]),2.)["inward"],1.5)


def measure(path, sites, reference):
    run = path.parent.parent
    summary = read(run/"summary.json")
    assert summary["model"]=="q" and summary["checkpoint_bytes"]==path.stat().st_size
    assert summary["particles"]==summary["sinks"]==summary["active_stars"]==0
    cfg = fields(run/"effective.nml",{"mond_type","mond_mu_type","a0_mond","g_ext_mond"})
    assert cfg["mond_type"]==cfg["mond_mu_type"]=="1"
    assert [float(x) for x in cfg["g_ext_mond"].split(",")]==[0.,0.,0.]
    a0 = float(cfg["a0_mond"].replace("d","e"))/100.
    np.testing.assert_allclose(a0,1.2e-10,rtol=1.e-12,atol=0)
    meta = read_info(path.with_name("info_"+path.stem[-5:]+".txt"))
    with h5py.File(path,"r") as f:
        h = f["header"].attrs
        assert h["qumond_force_enabled"].item()==1
        assert h["qumond_source_generation"].item()==h["nstep_coarse"].item()==reference["step"]
        assert [h[k].item() for k in ("levelmin","nlevelmax","nboundary","boxlen")]==[8,20,0,1]
        a,h0,om,box = [h[k].item() for k in ("aexp","h0","omega_m","boxlen_ini")]
        np.testing.assert_allclose([a,h0,om], [meta["aexp"],meta["H0"],meta["omega_m"]],rtol=1.e-12)
        np.testing.assert_allclose([a,om,box],[reference["aexp"],.0493017,25.],rtol=1.e-6)
        data = restrict(f,summary,with_gravity=True)
    units = physical_units(path,a,box,h0,om)
    norm = units.box_kpc*M_PER_KPC/units.time_seconds**2
    hrate = reference["H_kms_kpc"]*1000/M_PER_KPC
    e2 = om/a**3+meta["omega_k"]/a**2+meta["omega_l"]
    np.testing.assert_allclose(hrate,h0*np.sqrt(e2)/M_PER_KPC,rtol=1.e-12,atol=0)
    slope = -(3*om/a**3+2*meta["omega_k"]/a**2)/(2*e2)
    rho = data[0].copy()
    samples = {}
    for name,xyz in sites.items():
        local = data[(slice(None),*xyz.T)].T
        mass = local[:,0]
        place = ((xyz-xyz[0]+N//2)%N-N//2)*(units.box_kpc*M_PER_KPC/N)
        vel = local[:,1:4]/mass[:,None]*norm*units.time_seconds
        acc = local[:,4:]/mass[:,None]*norm
        d = dilation(place,vel,mass,hrate)["proper_over_H"]
        np.testing.assert_allclose(d,reference["sites"][name]["proper_over_H"],rtol=0,atol=1e-11)
        w = mass/mass.sum()
        kinetic = (w@((vel-w@vel)**2).sum(axis=1))/(hrate**2*(w@((place-w@place)**2).sum(axis=1)))
        kinematic = kinetic-(d-1)*(slope+2*d)
        samples[name] = (place,mass,acc,dict(D=d, kinetic=float(kinetic),
                         kinematic=float(kinematic),native=projection(place,acc,mass,hrate)))
    del data
    sources,fraction = split(rho)
    np.testing.assert_allclose(fraction,reference["fundamental_density_fraction"],rtol=1.e-10,atol=0)
    result = dict(aexp=a,redshift=1/a-1,H_s=hrate, dlnH_dlna=slope,code_accel_m_s2=norm,
                  a0_m_s2=a0,fundamental_fraction=fraction,solves={},sites={})
    for case,source in sources.items():
        low = float(rho.mean()+source.min())
        assert low>0
        rhs = source*(1.5*om*a)
        rhs -= rhs.mean()
        gn,gq,en,eq = forces(rhs,a0/norm)
        result["solves"][case] = dict(min_gas_code=low,residual_newton=float(en),
                                      residual_qumond=float(eq))
        for name,xyz in sites.items():
            place,mass,acc,entry = samples[name]
            forces_at = {}
            for arm,g in (("newton",gn),("qumond",gq)):
                gs = g[(slice(None),*xyz.T)].T*norm
                forces_at[arm] = projection(place,gs,mass,hrate)
                if arm=="qumond" and case=="full":
                    w = mass/mass.sum()
                    diff = gs-acc
                    num = w@((diff-w@diff)**2).sum(axis=1)
                    den = w@((acc-w@acc)**2).sum(axis=1)
                    entry["relative_to_native_centred"] = float(np.sqrt(num/den))
            entry[case] = forces_at
        del gn,gq,rhs
    for name,(_,_,_,entry) in samples.items():
        for arm in ("newton","qumond"):
            full,other,first = [entry[k][arm] for k in ("full","without","only")]
            gap = full["inward"]-other["inward"]-first["inward"]
            if arm=="newton":
                np.testing.assert_allclose(gap,0.,atol=1e-10,rtol=0)
            entry[arm+"_nonadditivity"] = gap
        result["sites"][name] = entry
    return result


def main():
    checks()
    centres,sites = regions()
    ref = read("expansion.json")
    assert centres==ref["centres"]
    history = {}
    for line in Path("snapshots.txt").read_text().splitlines():
        stage,_,q = line.split()
        row = measure(Path(q),sites,ref["epochs"][stage]["q"])
        history[stage] = row
        for name in ("g451_4","q_parent_4"):
            ss = row["sites"][name]
            print(stage,name,ss["native"]["inward"],
                  *[ss[c]["qumond"]["inward"] for c in ("full","without","only")],flush=True)
    assert list(history)==["epoch","resume","extend","step621"]
    Path("mode_forces.json").write_text(json.dumps(history,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
