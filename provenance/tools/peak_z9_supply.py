"""Check geometry and the mass needed to resolve collapsing gas in the QUMOND parent."""
import json
from pathlib import Path
import numpy as np
from scipy.io import FortranFile

from peak_z9_flow import read_mesh, moment, N
from peak_z9_peaks import EPOCH, SHIFTS, sphere, masks, rates

q, meta = read_mesh("q", EPOCH)
hf = meta["hubble_kms_mpc"]
x = np.load("catalogue.npz",allow_pickle=False)
pos, t = x["q_xyz"],x["q_at_q"]
prior = json.loads(Path("peaks.json").read_text())
chosen = masks(t)["stable_core_three_axes"]
assert chosen.sum()==prior["selection"]["q"]["common"]["stable_core_three_axes"]==4
peak = np.array(prior["models"]["q"]["highest_cell"])
assert q[tuple(peak)][0]==q[...,0].max()
baseline = json.loads(Path("q/summary.json").read_text())
assert baseline["stars"]==baseline["sinks"]==0 and baseline["leaves"]==N**3
np.testing.assert_allclose(q[...,0].max(),1+baseline["final"]["maximum"],rtol=1.e-12)
# The reported parent IC density is delta_b in the GRAFIC file. Normalize by
# the actual mean before using its maximum as a bound on initial mass.
with FortranFile("q/ic8/ic_deltab","r") as f:
    header=f.read_record(np.uint8)
    assert header.size == 48
    dx0, x0, y0, z0, a0, om, ol, h0, ob = header[12:].view("<f4")
    np.testing.assert_allclose([a0,om,ol,h0,ob],[.01,.0493017,.9506983,67.36,.0493017],rtol=1.e-6)
    np.testing.assert_array_equal(header[:12].view("<i4"),[N]*3)
    d=np.stack([f.read_reals("<f4").reshape(N,N) for _ in range(N)]).T.astype(float)
assert np.isfinite(d).all() and d.min()>-1
np.testing.assert_allclose([d.min(),d.max(),d.std()],[baseline["initial"][k] for k in ("minimum","maximum","rms")],rtol=1e-12)
rho=(1+d)/(1+d.mean())
mask=json.loads(Path("zoom.json").read_text())
assert mask["site"]=="q_PP" and mask["radius_parent_cells"]==3
tag=mask["levels"]["14"]
samples=tag["marked"]
assert samples==30114000 and tag["inner_cells"]==33*64**3
# This uses the entire stored fine cube as an optimistic upper limit too.
volumes=dict(tag=samples/64**3,box=np.prod(tag["shape"])/64**3)
initial_mass = {name:v*rho.max() for name,v in volumes.items()}
summary=dict(initial_max_over_mean=rho.max(),initial_volumes=volumes,
             max_initial_mass_parent_cells=initial_mass,centres=[])
# Apply the mass condition to the whole catalogue before interpreting the four sites.
summary["capacity_counts"] = {}
for label,select in {"all":np.ones(len(pos),bool),"stable":masks(t)["stable_core"],
                     "three_axes":chosen}.items():
    sample = summary["capacity_counts"][label] = dict(count=int(select.sum()))
    for j,radius in enumerate((2,4)):
        masses = t[j,select,0]*len(sphere(radius))
        sample[str(radius)] = dict(min_mass=masses.min(),max_mass=masses.max(),
            fits_by_mass={name:int((masses<=cap).sum()) for name,cap in initial_mass.items()})
for index in np.flatnonzero(chosen):
    p=pos[index]
    distance=np.linalg.norm((p-peak+N//2)%N-N//2)
    entry=dict(central_cell_mass=q[tuple(p)][0],rank=int(index)+1,xyz=p.tolist(),distance_to_highest_cells=distance,radii=[])
    for j,radius in enumerate((2,4)):
        dx=sphere(radius)
        locations=np.vstack([p,p+SHIFTS])
        coords=tuple(((locations[:,None,:]+dx)%N).transpose(2,0,1))
        gas=q[coords]
        m=gas[...,0]
        vel=gas[...,1:4]
        r=dx*meta["proper_cell_mpc"]
        c=moment(m,vel,r,hf)
        last=rates(m,vel,r,hf)[:,-1]
        np.testing.assert_allclose([m[0].mean(),c[0],last[0],min(c[1:])],
                                   t[j,index,[0,1,4,6]],rtol=1e-10,atol=1e-11)
        cut=m[:1].copy()
        cut[0,cut.argmax()]=0
        cut_last=rates(cut,vel[:1],r,hf)[0,-1]
        uniform=rates(np.ones_like(m[:1]),vel[:1],r,hf)[0,-1]
        # Express the gas mass in units of the mean mass per parent cell.
        mass=m[0].sum()
        min_volume=mass/rho.max()
        needed=min_volume*64**3
        assert mass>0 and needed>0
        entry["radii"].append(dict(radius=radius,C=c[0],principal_max=last[0],
             principal_max_excised=cut_last,principal_max_uniform=uniform,
             shifted_max=last[1:].max(),negative_all_axes_shifts=int((last[1:]<0).sum()),
             fixed_position_initial_over_mean=rho[coords][0].mean(),
             gas_mass_parent_cells=mass,min_volume_parent_cells=min_volume,
             min_spherical_radius_mpc_h=(3*min_volume/(4*np.pi))**(1/3)*100/N,
             l14_equivalent_cells=int(np.ceil(needed)),
             max_initial_fraction={k:min(1.,v/mass) for k,v in initial_mass.items()}))
    entry["negative_all_perturbations"]=all(
        max(a["shifted_max"],a["principal_max_excised"],a["principal_max_uniform"])<0
        for a in entry["radii"])
    summary["centres"].append(entry)
print(json.dumps(summary,indent=2,allow_nan=False))
