"""Compare tagged gas velocities with the growth of its rms radius in G451."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from lcdm_g434_trace_density import grid
from ramses_snapshot_units import M_PER_KPC, physical_units
from zoom_paired_ages import read_info


def add(moment, r, v, w, width):
    # Positions and cell widths in proper kpc, peculiar velocities in km/s.
    # Account for the variance of a uniform cube in each spatial direction.
    moment[0] += w.sum()
    moment[1:4] += w @ r
    moment[4:7] += w @ v
    moment[7] += w @ np.einsum("ij,ij->i",r,r)
    moment[8] += w.sum() * width**2/4
    moment[9] += w @ np.einsum("ij,ij->i",r,v)


def rate(moment, hubble):
    mass = moment[0]
    assert mass > 0 and hubble > 0 and np.isfinite(moment).all()
    raw = moment/mass
    x, u = raw[1:4], raw[4:7]
    radius2 = raw[7]-x@x+raw[8]
    assert radius2 > 0
    pec = (raw[9]-x@u)/(hubble*radius2)
    return dict(mass=mass, rms_proper_kpc=np.sqrt(radius2),
                offset_kpc=x.tolist(), bulk_kms=u.tolist(),
                peculiar_over_H=pec, proper_over_H=1+pec)


def test():
    pos = np.mgrid[-2:3,-2:3,-2:3].reshape(3,-1).T.astype(float)
    weights = np.arange(1.,1+len(pos))
    for alpha in (-3.,0.,.02):
        v = 2*alpha*pos + np.cross(pos,[.5,2.,1.]) + [4.,-7.,8.]
        mom = np.zeros(10)
        for chunk in np.array_split(np.arange(len(pos)),4):
            add(mom,pos[chunk]+[2.,1.,-3.],v[chunk],weights[chunk],0.)
        np.testing.assert_allclose(rate(mom,2.)["proper_over_H"],1+alpha,rtol=0,atol=2.e-14)
    mom = np.zeros(10)
    add(mom,np.zeros((1,3)),np.ones((1,3)),np.ones(1),2.)
    assert rate(mom,1.)["rms_proper_kpc"] == 1.


def initial(folder, model, observe=None):
    om = .315 if model=="l" else .0493017
    mask, start = grid(folder/"ic_refmap",99,omega_m=om)
    fields = []
    for name in ("deltab","velbx","velby","velbz"):
        values, off = grid(folder/("ic_"+name),99,omega_m=om)
        np.testing.assert_array_equal(start,off)
        assert values.shape == mask.shape
        fields.append(values)
    length = .01*25*1000/.6736
    hubble = .06736*np.sqrt(om/.01**3+1-om)
    mom = np.zeros(10)
    for z,plane in enumerate(mask):
        y,x = np.nonzero(plane)
        if not len(x):
            continue
        r = ((np.column_stack([x,y,np.full(len(y),z)])+start+.5)/4096-.5)*length
        rho = 1.+fields[0][z,y,x].astype(float)
        v = np.column_stack([vel[z,y,x] for vel in fields[1:]]).astype(float)
        w = rho*(.0493017/om)/8**12
        add(mom,r,v,w,length/4096)
        if observe is not None:
            observe(r, v, w, length/4096, length, None)
    return .01,hubble,np.stack((mom,mom))


def evolved(path,model,observe=None):
    meta = read_info(path.with_name("info_"+path.stem[-5:]+".txt"))
    mom = np.zeros((2,10))
    with h5py.File(path) as f:
        h = f["header"].attrs
        a,h0,om,width = [h[k].item() for k in ("aexp","h0","omega_m","boxlen_ini")]
        np.testing.assert_allclose([om,width],[.315 if model=="l" else .0493017,25],rtol=1e-6)
        units = physical_units(path,a,width,h0,om)
        scale = units.box_kpc*M_PER_KPC/units.time_seconds/1000
        # Use the declared comoving length for every epoch, including the IC.
        # Both recorded length and time use 3.08e24 cm per Mpc. Their ratio
        # gives the same peculiar velocity as the nominal box convention.
        length = width*1000*a/(h0/100)
        cm_per_mpc = units.box_kpc/length*M_PER_KPC*1.e5
        np.testing.assert_allclose([cm_per_mpc,scale],[3.08e24,100*width/a],rtol=1.e-12,atol=0)
        hubble = h0*np.sqrt(om/a**3+meta["omega_k"]/a**2+meta["omega_l"])/1000
        for level in range(8,21):
            key = f"level_{level}"
            if key not in f["hydro"]:
                continue
            mesh, gas = f["amr"][key],f["hydro"][key]
            for i in range(0,len(mesh["xg_1"]),32768):
                sl = slice(i*8,(i+32768)*8)
                tag = gas["uold_18" if model=="l" else "uold_19"][sl]
                idx = np.flatnonzero((mesh["son_flag"][sl]==0) & (tag!=0))
                if not idx.size:
                    continue
                xyz = np.column_stack([mesh[f"xg_{n}"][i:i+32768] for n in (1,2,3)])
                pos = 2*grid_parent_coordinates(xyz,level)[idx//8]+CHILD_BITS[idx%8]
                r = ((pos+.5)/2**level-.5)*length
                rho = gas["uold_1"][sl][idx]
                assert (rho>0).all()
                v = np.column_stack([gas[f"uold_{n}"][sl][idx] for n in (2,3,4)])*scale/rho[:,None]
                w = tag[idx]/8.**level
                add(mom[0],r,v,w,length/2**level)
                core = tag[idx]>=.99*rho
                if observe is not None:
                    observe(r, v, w, length/2**level, length, core)
                add(mom[1],r[core],v[core],w[core],length/2**level)
    return a,hubble,mom


def main(stage):
    test()
    prior = json.loads(Path("history.json").read_text())
    table = {"l":[], "q":[]}
    rows = [line.split() for line in Path("snapshots.txt").read_text().splitlines()]
    for epoch,l,q in [("initial","ic","ic"), *rows]:
        for m,src in (("l",l),("q",q)):
            if src=="q_only":
                continue
            ref = prior[epoch]["models"][m]
            a,hubble,mom = initial(stage/m/"ic12",m) if src=="ic" else evolved(Path(src),m)
            allgas,core = [rate(row,hubble) for row in mom]
            np.testing.assert_allclose([a,allgas["mass"],allgas["rms_proper_kpc"]],
                 [ref["aexp"],ref["tracer_mass_code"],ref["rms_proper_kpc"]],rtol=2.e-7,atol=0)
            entry = dict(epoch=epoch, aexp=a, z=1/a-1, H_kms_kpc=hubble, all_tag=allgas,
                         tag_fraction_ge_099=core, excluded_mass_fraction=1-core["mass"]/allgas["mass"])
            if table[m]:
                prev = table[m][-1]
                dloga = np.log(a/prev["aexp"])
                assert dloga>0
                old = prev["all_tag"]
                actual = np.log(ref["rms_cMpc_h"]/prior[prev["epoch"]]["models"][m]["rms_cMpc_h"])
                predicted = .5*dloga*(old["peculiar_over_H"]+allgas["peculiar_over_H"])
                entry.update(delta_ln_comoving_radius=actual,trapezoidal_prediction=predicted,
                             difference=actual-predicted)
            table[m].append(entry)
            print(epoch,m,allgas["proper_over_H"],core["proper_over_H"],flush=True)
    for rows in table.values():
        rows[-1]["sum_to_last"] = {k:sum(e[k] for e in rows[1:]) for k in
                                 ("delta_ln_comoving_radius","trapezoidal_prediction","difference")}
        common = next(e for e in rows if e["epoch"]=="extend")
        common["sum_to_common"] = {k:sum(e[k] for e in rows[1:rows.index(common)+1]) for k in
                                   ("delta_ln_comoving_radius","trapezoidal_prediction","difference")}
    Path("rates.json").write_text(json.dumps(table,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
