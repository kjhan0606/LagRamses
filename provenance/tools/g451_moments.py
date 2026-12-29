"""Tagged gas response to the actual composite force in the G451 baryon runs."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import M_PER_KPC, physical_units
from zoom_gravity_control import publications
from zoom_paired_ages import read_info


def read(path):
    return json.loads(Path(path).read_text())


def add(acc, x, u, g, w, side):
    # Raw moments in supercomoving code units. x is relative to the box centre.
    a = np.column_stack((x, u, g))
    acc[0] += w.sum()
    acc[1:10] += w @ a
    for k, (p, q) in enumerate(((x,x),(u,u),(g,g),(x,u),(x,g),(u,g))):
        acc[10+k] += w @ np.einsum("ij,ij->i",p,q)
    acc[16] += w.sum()*side**2/4
    acc[17] += np.abs(w[np.max(np.abs(x),axis=1)>.25]).sum()
    acc[18] -= w[w<0].sum()


def moments(acc, hubble):
    assert np.isfinite(acc).all() and acc[0] > 0 and hubble > 0
    m = acc/acc[0]
    assert max(m[17:]) < 1.e-12
    x,u,g = m[1:10].reshape(3,3)
    r2 = m[10] - x@x + m[16]
    v2 = m[11] - u@u
    g2 = m[12] - g@g
    xu,xg,ug = m[13:16] - np.array([x@u,x@g,u@g])
    assert r2>0 and v2 >= 0 and g2 >= 0
    assert xu*xu <= r2*v2*(1+1.e-9) and xg*xg <= r2*g2*(1+1.e-9)
    return dict(mass=acc[0], mean_x=x.tolist(), mean_u=u.tolist(), mean_g=g.tolist(),
                r2=r2, v2=v2, g2=g2, xu=xu, xg=xg, ug=ug,
                bulk_rms_g=np.linalg.norm(g), relative_rms_g=np.sqrt(g2),
                proper_over_H=1+xu/(hubble*r2), inward=-xg/(hubble**2*r2),
                relative_speed_over_HR=np.sqrt(v2)/(hubble*np.sqrt(r2)),
                kinetic_plus_gravity=v2+xg)


def tests():
    # A free, expanding cloud with a uniform acceleration has no relative gravity.
    p = np.array([[1,0,0],[0,1,0],[0,0,1],[-1,0,0],[0,-1,0],[0,0,-1]])/32
    for alpha in (-2.,0.,3.):
        a = np.zeros(19)
        for ids in (slice(0,2),slice(2,6)):
            s = p[ids]
            add(a,s+.125,2*s+.25,alpha*s-.5,np.ones(len(s)),0.)
        m = moments(a,2.)
        np.testing.assert_allclose([m["proper_over_H"],m["inward"],m["kinetic_plus_gravity"]],
                                   [2.,-alpha/4,(4+alpha)/1024],atol=1.e-14,rtol=0)
    # Check the finite-interval derivative for a freely streaming tracer.
    def free(t):
        a = np.zeros(19)
        add(a,p*(1+2*t),2*p,np.zeros_like(p),np.ones(len(p)),.01)
        return moments(a,1.)
    np.testing.assert_allclose(free(.5)["xu"]-free(0.)["xu"],.5*free(0.)["v2"])
    print("PASS uniform gravity, inward and outward accelerations, bulk velocity and free expansion", flush=True)


def sample(path, q, expected, prior):
    run = path.parents[1]
    now = read(run/"summary.json")
    assert now["checkpoint_bytes"] == path.stat().st_size
    assert not any(now[k] for k in ("particles","active_stars","sinks","cumulative_births"))
    info = read_info(path.with_name("info_"+path.stem[-5:]+".txt"))
    pub = publications(run,"T" if q else "F")
    with h5py.File(path) as f:
        h = f["header"].attrs
        clock = h["qumond_proper_time"].item()
        step, t, a, om, ob, h0, box = (h[k].item() for k in
            ("nstep_coarse","time","aexp","omega_m","omega_b","h0","boxlen_ini"))
        assert step==now["step"]==h["qumond_source_generation"].item()
        assert h["qumond_force_enabled"].item()==int(q)
        assert h["qumond_source_mode"].item()==(127 if q else 63)
        assert [h[k].item() for k in ("levelmin","nlevelmax","nboundary","boxlen")]==[8,20,0,1]
        assert f["particles"].attrs["npart_total"].item()==f["sinks"].attrs["nsink"].item()==0
        np.testing.assert_allclose([om,ob,h0,box],[.0493017,.0493017,67.36,25],rtol=1.e-6)
        np.testing.assert_allclose([a,om,h0],[info["aexp"],info["omega_m"],info["H0"]],rtol=1.e-12)
        units = physical_units(path,a,box,h0,om)
        velocity = units.box_kpc*M_PER_KPC/units.time_seconds/1000
        np.testing.assert_allclose(velocity,100*box/a,rtol=1.e-12)
        hubble = a**2*np.sqrt(om/a**3 + info["omega_k"]/a**2 + info["omega_l"])
        matches = pub[(pub[:,0]==step-1) & (abs(pub[:,1]-t)<1.e-10)]
        assert len(matches)>0
        published = matches[-1]
        stats = np.zeros((2,19))
        box_g2 = 0.
        volume = 0.
        count = 0
        for level in range(8,21):
            name = f"level_{level}"
            if name not in f["amr"]:
                continue
            mesh = f["amr"][name]
            if not len(mesh["xg_1"]):
                continue
            gas,gravity = f["hydro"][name],f["gravity"][name]
            for i in range(0,len(mesh["xg_1"]),32768):
                sl = slice(8*i,8*(i+32768))
                leaf = np.flatnonzero(mesh["son_flag"][sl]==0)
                if not leaf.size:
                    continue
                count += len(leaf)
                volume += len(leaf)/8.**level
                acc = np.column_stack([gravity[f"f_{n}"][sl][leaf] for n in (1,2,3)])
                assert np.isfinite(acc).all()
                box_g2 += np.sum(acc*acc)/8.**level
                tags = gas["uold_19"][sl][leaf]
                take = tags!=0
                if not take.any():
                    continue
                idx = leaf[take]
                g,tag = acc[take],tags[take]
                centres = np.column_stack([mesh[f"xg_{n}"][i:i+32768] for n in (1,2,3)])
                cells = 2*grid_parent_coordinates(centres,level)[idx//8]+CHILD_BITS[idx%8]
                x = (cells+.5)/2**level-.5
                rho = gas["uold_1"][sl][idx]
                assert np.all((rho>0)&(tag>=-rho*1.e-7)&(tag<=rho*(1+1.e-7)))
                u = np.column_stack([gas[f"uold_{n}"][sl][idx] for n in (2,3,4)])/rho[:,None]
                w = tag/8.**level
                add(stats[0],x,u,g,w,2.**-level)
                sel = tag>=.99*rho
                add(stats[1],x[sel],u[sel],g[sel],w[sel],2.**-level)
    assert count==published[2]==now["leaves"] and volume==1
    np.testing.assert_allclose(np.sqrt(box_g2),published[9],rtol=1.e-10,atol=0)
    full,core = [moments(r,hubble) for r in stats]
    np.testing.assert_allclose(full["mass"],now["tagged_mass_box" if q else "tag_mass_code"],rtol=1.e-10,atol=0)
    if expected is not None:
        for entry,key in ((full,"all_tag"),(core,"tag_fraction_ge_099")):
            ref = expected[key]
            np.testing.assert_allclose([entry["mass"],entry["proper_over_H"],np.sqrt(entry["r2"])*box*a*1.e5/h0],
                                       [ref["mass"],ref["proper_over_H"],ref["rms_proper_kpc"]],rtol=1.e-10,atol=0)
    if step==160:
        np.testing.assert_allclose([a,full["mass"],velocity*np.sqrt(full["v2"]),np.sqrt(box_g2)],
            [prior[k] for k in ("aexp","tag_mass_code","tagged_rms_relative_kms","field_rms_code")],rtol=1.e-9,atol=0)
    print(step,a,full["proper_over_H"],full["inward"],core["inward"],flush=True)
    return dict(step=step, a=a, z=1/a-1, time=t, proper_clock=clock,
                H_code=hubble, leaves=count, box_rms_g=np.sqrt(box_g2), all_tag=full, core=core)


def interval(first,last):
    dt = last["time"]-first["time"]
    assert dt>0
    now,then = last["all_tag"],first["all_tag"]
    measured = now["xu"]-then["xu"]
    kin,grav = [.5*dt*(now[k]+then[k]) for k in ("v2","xg")]
    return dict(steps=[first["step"],last["step"]],dt=dt,delta_xu=measured,
                kinetic=kin,gravity=grav,remainder=measured-kin-grav)


def main():
    tests()
    epochs = {r["epoch"]:r for r in read("rates.json")["q"]}
    rows = []
    control = read("reference.json")
    if len(sys.argv)==1:
        for line in Path("snapshots.txt").read_text().splitlines():
            name,_,path = line.split()
            rows.append(sample(Path(path),True,epochs[name],control))
    else:
        rows = read("expected.json")["qumond"]
    assert [row["step"] for row in rows]==[160,320,480,621]
    result = dict(qumond=rows, intervals=[interval(a,b) for a,b in zip(rows,rows[1:])])
    if len(sys.argv)>1:
        n = Path(sys.argv[1])
        ref = read(n/"comparison.json")
        assert ref["qumond"]==control
        newton = sample(n/"output_00001/data_00001.h5",False,None,ref["newton"])
        q = rows[0]
        for k in ("time","proper_clock","a","H_code"):
            np.testing.assert_allclose(q[k],newton[k],rtol=1.e-12,atol=1.e-12)
        result["newton"] = newton
        result["difference_q_minus_n"] = {k:q["all_tag"][k]-newton["all_tag"][k] for k in
                                         ("r2","xu","inward","proper_over_H","relative_rms_g")}
        np.testing.assert_allclose(q["box_rms_g"]/newton["box_rms_g"],ref["rms_acceleration_ratio"],rtol=1.e-10)
        initial = epochs["initial"]["all_tag"]
        for label,r in (("newton",newton),("qumond",q)):
            ratio = np.sqrt(r["all_tag"]["r2"])*25.e5/67.36*.01/initial["rms_proper_kpc"]
            result[label+"_radius_change"] = ratio-1
    Path("moments.json").write_text(json.dumps(result,allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    main()
