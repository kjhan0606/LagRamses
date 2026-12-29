"""Exterior peculiar accelerations at fixed comoving locations in the G451 zoom."""
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from g451_expansion import N, SHAPE, read, regions, restrict
from g451_gas_peaks import sphere
from g451_six import traces
from g451_paired_force import dark_matter, newton
from g451_mode_forces import projection
from ramses_snapshot_units import physical_units, M_PER_KPC

A0 = 1.2e-10
A = sphere(4)
CUTS = (4, 8, 16)


def indices(xyz):
    return tuple(np.moveaxis(xyz % N, -1, 0))


def targets():
    groups, _ = traces()
    old, sites = regions()
    centres = {}
    for k, cells in sorted(groups.items()):
        # Find the centroid before rounding, unwrapping across the periodic seams.
        delta = (cells-cells[0]+N//2) % N - N//2
        assert np.ptp(delta, axis=0).max() < N//2
        centres[str(k)] = np.rint(cells[0]+delta.mean(0)).astype(int) % N
    np.testing.assert_array_equal(centres["451"], old["g451"])
    centres["q_parent"] = np.array(old["q_parent"])
    for label, key in (("451","g451_4"), ("q_parent","q_parent_4")):
        np.testing.assert_array_equal((centres[label]+A) % N, sites[key])
    assert len(A) == 257
    return centres


def kernels():
    # Subtract the exact contribution of the excised density contrast from
    # the full periodic Newtonian solve. Do not split a nonlinear QUMOND field.
    pulse = np.full(SHAPE, -1./N**3)
    pulse[0,0,0] += 1.
    g, _ = newton(pulse)
    assert g[0,1,0,0] < 0
    result = {}
    for radius in CUTS:
        b = sphere(radius)
        op = g[(slice(None), *indices(A[:,None]-b[None,:]))].transpose(1,0,2)
        assert op.shape == (len(A),3,len(b))
        if radius == 4:
            np.testing.assert_allclose(op, -op.transpose(2,1,0), rtol=0, atol=1.e-9)
        result[radius] = b, np.ascontiguousarray(op.reshape(3*len(A), len(b)))
    return result


def rms(field):
    return float(np.sqrt(np.mean(np.sum((field-field.mean(axis=0))**2, axis=1))))


def angle(a,b):
    return float(np.rad2deg(np.arccos(np.clip((a@b)/(np.linalg.norm(a)*np.linalg.norm(b)), -1.,1.))))


def sample(stage, model, path, centres, ops, references, rows, checks, *, new_lcdm=False, observe=None):
    if new_lcdm:
        assert model=='l' and stage in ('extend','step621')
    state = read(path.parents[1]/"summary.json")
    ref = references["epochs"][stage][model]
    assert state["model"]==model and state["checkpoint_bytes"]==path.stat().st_size
    assert not any(state[k] for k in ("active_stars","sinks","nonzero_particle_epochs","cumulative_births"))
    with h5py.File(path, "r") as f:
        h = f["header"].attrs
        a,h0,om,ob,box = [h[k].item() for k in ("aexp","h0","omega_m","omega_b","boxlen_ini")]
        np.testing.assert_allclose(a, ref["aexp"], rtol=1.e-12)
        np.testing.assert_allclose([om,ob,box],[.315 if model=="l" else .0493017,.0493017,25],rtol=1.e-6)
        assert h["nstep_coarse"].item()==state["step"]==ref["step"]
        assert h["levelmin"].item()==8 and h["nboundary"].item()==0
        rho = restrict(f,state)[0].copy()
        count = f["particles"].attrs["npart_total"].item()
        assert count==state["particles"] and (count==0)==(model=="q")
        dm = dark_matter(f["particles"], count)[N] if model=="l" else None
    np.testing.assert_allclose(rho.mean(), ob/om, rtol=1.e-7)
    if dm is not None:
        np.testing.assert_allclose(dm.mean(), 1-ob/om, rtol=1.e-5)
    u = physical_units(path,a,box,h0,om)
    dx = u.box_kpc/N
    np.testing.assert_allclose(dx, ref["cell_kpc"], rtol=1.e-11)
    pos = A*dx*M_PER_KPC
    H = ref["H_kms_kpc"]*1000/M_PER_KPC
    norm = (1.5*om*a)*u.box_kpc*M_PER_KPC/u.time_seconds**2/A0
    xyz = np.array(list(centres.values()))
    apertures = indices(xyz[:,None]+A)
    weights = rho[apertures]
    for source in (("gas","total") if model=="l" else ("gas",)):
        density = rho if source=="gas" else rho+dm
        rhs = (density-density.mean())*norm
        rhs -= rhs.mean()
        g, residual = newton(rhs)
        full = g[(slice(None), *apertures)].transpose(1,2,0)
        del g
        for cut, (b, op) in ops.items():
            local = rhs[indices(xyz[:,None]+b)]
            inside = (local @ op.T).reshape(full.shape)
            outside = full-inside
            # Independently recompute the masked field for one target at
            # each radius, cycling through the paired and most asymmetric sites.
            check_site = {"4":"451", "8":"q_parent", "16":"503"}[str(cut)]
            k = list(centres).index(check_site)
            clipped = rhs.copy()
            clipped[indices(xyz[k]+b)] = 0.
            clipped -= clipped.mean()
            direct, masked_error = newton(clipped)
            difference = np.max(np.abs(direct[(slice(None), *indices(xyz[k]+A))].T-outside[k]))
            assert difference < 1.e-11, difference
            del direct, clipped
            checks.append(dict(stage=stage, model=model, source=source, cut=cut,
                               site=check_site, full_residual=residual, masked_residual=masked_error,
                               max_absolute_a0=difference))
            for site, mass, f, inner, ext in zip(centres, weights, full, inside, outside, strict=True):
                c, ci, ce = [projection(pos, field*A0, mass, H) for field in (f,inner,ext)]
                np.testing.assert_allclose(ci["inward"]+ce["inward"], c["inward"], atol=1.e-12,rtol=0)
                if site in ("451","q_parent") and not new_lcdm:
                    key = "g451_4" if site=="451" else "q_parent_4"
                    np.testing.assert_allclose(mass.mean()*om/ob,ref["sites"][key]["mean_over_cosmic"],rtol=1.e-10)
                    if model=="q":
                        prior = references["forces"][stage]["sites"][key]["full"]["newton"]
                        np.testing.assert_allclose(c["inward"],prior["inward"],rtol=0,atol=1.e-11)
                        np.testing.assert_allclose(c["bulk_m_s2"],prior["bulk_m_s2"],rtol=1.e-9,atol=1.e-23)
                bulk = ext.mean(axis=0)
                strength = np.linalg.norm(bulk)
                assert strength > 0 and rms(inner)>0
                rows.append(dict(stage=stage, z=1/a-1, model=model, source=source, site=site,
                                 cut_cells=cut, cut_kpc=dx*cut, aperture_kpc=dx*4,
                                 gx=bulk[0], gy=bulk[1], gz=bulk[2], strength=strength,
                                 mass_weighted=np.linalg.norm(ce["bulk_m_s2"])/A0,
                                 rms_ext=rms(ext), rms_int=rms(inner), rms_ext_over_mean=rms(ext)/strength,
                                 rms_ext_over_int=rms(ext)/rms(inner), C_ext=ce["inward"],
                                 C_int=ci["inward"], C_full=c["inward"]))
                if observe is not None:
                    observe(rows[-1],pos,H,ext,inner)
        print(stage, model, source, len(rows), flush=True)


def compare(rows, centres, stages=("epoch","resume","extend")):
    paired = []
    for stage in stages:
        for cut in CUTS:
            group = {(r["model"],r["source"],r["site"]):r for r in rows
                     if r["stage"]==stage and r["cut_cells"]==cut}
            def fetch(m,src,label):
                row = group[m,src,label]
                return np.array([row[k] for k in ("gx","gy","gz")])
            for site in centres:
                l = fetch("l","gas",site)
                q = fetch("q","gas",site)
                total = fetch("l","total",site)
                np.testing.assert_allclose(group["l","gas",site]["z"],group["q","gas",site]["z"],rtol=1.e-12)
                paired.append(dict(stage=stage,site=site,cut_cells=cut,gas_angle_deg=angle(l,q),
                                   lcdm_total_gas_angle_deg=angle(l,total),
                                   q_over_l_gas=np.linalg.norm(q)/np.linalg.norm(l),
                                   lcdm_total_over_gas=np.linalg.norm(total)/np.linalg.norm(l)))
    return paired


def write(name, rows):
    with open(name, "x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    centres = targets()
    ops = kernels()
    references = read("expansion.json")
    references["forces"] = read("mode_forces.json")
    rows, checks = [], []
    for line in Path("snapshots.txt").read_text().splitlines():
        stage,l,q = line.split()
        for model, path in (("l",l),("q",q)):
            if path=="q_only":
                assert stage=="step621" and model=="l"
                continue
            sample(stage, model, Path(path), centres, ops, references, rows, checks)
    assert len(rows)==210 and len(checks)==30
    paired = compare(rows, centres)
    assert len(paired)==63
    write("fields.csv",rows)
    write("paired.csv",paired)
    out = dict(centres={k:v.tolist() for k,v in centres.items()},checks=checks)
    Path("checks.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
