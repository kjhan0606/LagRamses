"""Column virial diagnostic at fixed cylindrical radius on the DDO 154 pilot."""
import hashlib
import json
from pathlib import Path

import numpy as np

from ddo154_reference_grid import GRIDS, TRIPLETS, UNITS_TIME_S, dm_v2, solve_disc, sources
from ngc2403_fr02_periodic_boxes import reflect


def quadrature(h, cell, extent=16):
    """Integrate z Kz exp(-z/h) dz/h, splitting the linear interpolant at grid centres."""
    edge = np.unique(np.r_[0., np.arange(cell/2, extent*h, cell), min(12,extent)*h, extent*h])
    x, w = np.polynomial.legendre.leggauss(6)
    width = np.diff(edge)[:, None]/2
    z = edge[:-1, None]+width*(1+x)
    return z.ravel(), (width*w*z*np.exp(-z/h)/h).ravel()


def restoring(phi, r, z, cell, velocity_unit):
    """Mean dPhi/dz in (km/s)^2/kpc above the disc. Positive denotes restoring."""
    n = len(phi)
    if (phi.shape != (n,n,n) or not np.isfinite([cell,velocity_unit]).all()
            or min(cell,velocity_unit) <= 0 or not np.isfinite(np.r_[r,z]).all()
            or min(r) <= 0 or min(z) < 0 or max(max(r),max(z)) >= (n-3)*cell):
        raise ValueError("Invalid column domain")
    az = np.arange(64)*2*np.pi/64
    x, y = [r[:,None]*f(az)/cell-.5 for f in (np.cos,np.sin)]
    u = z/cell-.5
    i,j,k = [np.floor(a).astype(int) for a in (x,y,u)]
    # Interpolate the azimuthal mean of the signed force between z centres.
    nodes, inverse = np.unique(np.r_[k,k+1], return_inverse=True)
    force = np.zeros((len(r),len(nodes)))
    for a, wx in enumerate((1-(x-i),x-i)):
        for b, wy in enumerate((1-(y-j),y-j)):
            def value(step):
                return phi[reflect(i+a,n)[:,:,None],reflect(j+b,n)[:,:,None],reflect(nodes+step,n)]
            grad = 8*(value(1)-value(-1))-(value(2)-value(-2))
            force += ((wx*wy)[:,:,None]*grad).mean(axis=1)
    lo,hi = np.split(inverse,2)
    return (force[:,lo]*(1-(u-k))+force[:,hi]*(u-k))*velocity_unit**2/(12*cell)


def halo_force(r, z, halo):
    s = np.hypot(r[:,None],z)
    return dm_v2(s,halo["dmo_m200c_msun"],halo["r200c_kpc"],halo["c200c"])*z/s**2


def moments(force, z, weights, h, vd):
    if not np.isfinite(force).all() or np.any(force < 0):
        raise ValueError("Non-restoring force or invalid field")
    sigma = np.sqrt(force @ weights)
    inner = np.sqrt(force @ (weights*(z < 12*h)))
    if np.any(sigma <= 0):
        raise ValueError("Missing vertical support")
    return dict(required_kms=sigma.tolist(), required_minus_iorio_kms=(sigma-vd).tolist(),
                increment_12_to_16h_kms=(sigma-inner).tolist())


def main(column=False,balance=False,pressure_only=False,joint_halo=False):
    if joint_halo and (column or balance or pressure_only):
        raise ValueError("Choose one analysis")
    if pressure_only and (column or balance):
        raise ValueError("Select only the archived pressure analysis")
    column = column or balance or pressure_only or joint_halo
    inputs = Path("inputs")
    for name, digest in {
        "iorio.txt":"203c7398ea8b0eee70d5d8d2855595e543512d5cf14d751f290b1376c73b5853",
        "fields.json":"4f8d4188e79615434073390c164d05d4b04d28608ece2d9d657cfbb086398f4d",
    }.items():
        if hashlib.sha256((inputs/name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    table = np.loadtxt(inputs/"iorio.txt")
    angle, vd, err = table[7:20:2, [0,8,9]].T
    np.testing.assert_array_equal(angle,np.arange(120,301,30))
    if not np.isfinite([vd,err]).all() or min(vd) <= 0 or min(err) <= 0:
        raise ValueError("Invalid dispersion")
    r = angle*4040*np.pi/648000
    archive = json.loads((inputs/"fields.json").read_text())
    if column:
        import ddo154_column as radial
        raw = (inputs/"profile.json").read_bytes()
        if hashlib.sha256(raw).hexdigest() != "827c7c8264243893dd3c53dff34f2de9acf4291d8bd1e80cf2bb1aab13608885":
            raise ValueError("Expected Grammar 1749741")
        profile = json.loads(raw)
        idx = profile["scored_indices"]
        np.testing.assert_allclose(np.array(profile["field_radii_kpc"])[idx],r,rtol=1.e-13)
    discs, anchors = sources(inputs)
    if pressure_only or joint_halo:
        if joint_halo:
            report = radial.archived_joint(r,profile,anchors,GRIDS)
        else:
            report = radial.archived_pressure(r,profile,anchors,GRIDS)
        with open("vertical.json","x") as stream:
            json.dump(report,stream,indent=2,allow_nan=False)
        return
    stars,gas = (np.loadtxt(inputs/name,skiprows=1) for name in ("star_profile_code.dat","hi_profile_code.dat"))
    report = analyze(table,archive,discs,anchors,stars,gas,profile if column else None,balance)
    with open("vertical.json","x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
    if balance:
        from ddo154_observed_sphere import from_columns
        fits = from_columns(json.loads(Path("vertical.json").read_text()),table,gas,GRIDS)
        with open("observed_sphere.json","x") as stream:
            json.dump(fits,stream,indent=2,allow_nan=False)


def verify_balance(report,table,grids):
    """Replay both gravity scores and the observed interval from the saved native weights."""
    from ddo154_balance import interval_decision, precision_ranges
    expected = [(h,box,mesh) for h in (.2,.65) for box,mesh in grids]
    cases = report["settings"]
    if [(r["height_kpc"],r["box_kpc"],r["mesh"]) for r in cases]!=expected:
        raise ValueError("Missing or reordered balance settings")
    groups = report["common_projection"]
    if set(groups)!={"0.2","0.65","both"}:
        raise ValueError("Incomplete common score comparison")
    vr,er,vd,ed = table[3:24,[2,3,8,9]].T
    speed,error = np.r_[vr,vd],np.r_[er,ed]
    for key,group in groups.items():
        indices = [i for i,label in enumerate(expected) if key=="both" or str(label[0])==key]
        if group["settings"]!=[list(expected[i]) for i in indices] or len(group["frozen"])!=len(indices):
            raise ValueError("Wrong projection setting order")
        rot,width = np.asarray(group["rotation_weights"]),np.asarray(group["width_weights"])
        if rot.shape!=(21,) or width.shape!=(21,):
            raise ValueError("Unexpected native weights")
        ends = np.r_[rot,width]*np.square([speed-error,speed+error])
        np.testing.assert_allclose(group["observed_interval"],[ends.min(axis=0).sum(),ends.max(axis=0).sum()],
                                   rtol=1.e-10,atol=1.e-9)
        for model in ("qumond","baryons"):
            scores = []
            for i in indices:
                record = cases[i]["balance"]
                field = record["profiles"]["qumond"] if model=="qumond" else record["baryons"]
                # u=0 gives rotation squared G and width squared D cos²(i).
                cos2 = np.cos(np.deg2rad(record["joint_support"]["qumond"]["inclination_deg"]))**2
                scores.append(rot@field["gravity_v2"]+cos2*(width@field["required_dispersion2"]))
            np.testing.assert_allclose(group["scores"][model],scores,rtol=1.e-9,atol=1.e-7)
        floor,ceiling = min(group["scores"]["qumond"]),max(group["scores"]["baryons"])
        np.testing.assert_allclose(group["lower"],floor-ceiling,rtol=1.e-10,atol=1.e-8)
        if group["interval_test"]!=interval_decision(group["scores"],group["observed_interval"]):
            raise ValueError("Inconsistent projected interval decision")
        if group["precision"]!=precision_ranges(group["scores"],np.r_[rot,width],speed,error):
            raise ValueError("Inconsistent precision ranges")
        if group["lower"]>1.e-7:
            np.testing.assert_allclose(group["midpoint"],(floor+ceiling)/2,rtol=1.e-10,atol=1.e-8)
        elif group["midpoint"] is not None:
            raise ValueError("Unexpected threshold without separation")


def analyze(table,archive,discs,anchors,stars,gas,profile,balance):
    """Run the fixed-source analysis after the input hashes and angles have passed."""
    column = profile is not None
    angle,vd,err = table[7:20:2,[0,8,9]].T
    r = angle*4040*np.pi/648000
    if column:
        import ddo154_column as radial
        idx = profile["scored_indices"]
    if balance:
        from ddo154_balance import evaluate, kernels, common_projection
        projected = []
        grid_r = table[3:24,0]*4040*np.pi/648000
        subset = slice(4,17,2)
        np.testing.assert_allclose(grid_r[subset],r)
        density = gas*np.array([64.,1.])
    else:
        grid_r,subset = r,slice(None)
    results = []
    for disc in discs:
        h = 64*disc["gas_exp_scaleheight_code"]
        for box,mesh in GRIDS:
            cell = box/mesh
            z, weights = quadrature(h,cell)
            columns, radial_fields = [], []
            support = []
            if balance and grid_r[-1]>=64*disc["gas_taper_start_code"]:
                raise ValueError("Window intersects taper")
            def sample(phi, speed):
                unit = disc["unit_length_cm"]/UNITS_TIME_S/1.e5
                vertical = restoring(phi,grid_r,z,cell,unit)
                columns.append(vertical[subset])
                if column:
                    fields = radial.radial_v2(phi,grid_r,z,cell,unit)
                    radial_fields.append(tuple(x[subset] for x in fields))
                    if balance:
                        support.append((fields[2],vertical))
            _,vb,vq = solve_disc(stars,gas,disc,.5,mesh//2,np.concatenate(list(TRIPLETS.values())),
                                 UNITS_TIME_S,4,dx=cell/64,sample_field=sample)
            for j,label in enumerate(TRIPLETS):
                old, = [x for x in archive if (x["gas_height_kpc"],x["box_kpc"],x["mesh"],x["triplet"])
                        == (h,box,mesh,label)]
                for speed,key in ((vb,"baryon_kms"),(vq,"qumond_kms")):
                    np.testing.assert_allclose(speed[j*3:j*3+3],old[key],rtol=1.e-9,atol=1.e-10)
            b,q = columns
            halos = [dict(anchor=name, halo=halo, **moments(b+halo_force(r,z,halo),z,weights,h,vd))
                     for name,group in anchors.items() for halo in group]
            results.append(dict(height_kpc=h,box_kpc=box,mesh=mesh,cell_kpc=cell,
                                baryons=moments(b,z,weights,h,vd),qumond=moments(q,z,weights,h,vd),nfw=halos))
            if column:
                old, = [s for s in profile["settings"] if (s["height_kpc"],s["box_kpc"],s["mesh"]) == (h,box,mesh)]
                for field,key in zip(radial_fields,("baryon_kms","qumond_kms"),strict=True):
                    np.testing.assert_allclose(np.sqrt(field[0]),np.array(old[key])[idx],rtol=1.e-9)
                results[-1]["spherical_column"] = radial.spherical_column(
                    r,z,weights,radial_fields[1][2]-radial_fields[0][2],q-b)
                results[-1]["joint_sphere"] = radial.joint_sphere(r,z,weights,results[-1]["spherical_column"])
                results[-1]["spherical_dispersion"] = radial.dispersion_range(results[-1]["spherical_column"],b@weights)
                results[-1]["radial"] = radial.compare(radial_fields,r,z,weights,h,anchors,old,profile["observations"])
                results[-1]["pressure_paths"] = radial.influence(r,results[-1]["radial"],profile["observations"])
                if balance:
                    (br,bz),(qr,qz) = support
                    models = {"qumond":(qr,qz)}
                    for name,group in anchors.items():
                        halo, = [a for a in group if a["stellar_offset_dex"]==a["concentration_offset_dex"]==0]
                        models[name] = (br+radial.halo_v2(grid_r,z,halo),bz+halo_force(grid_r,z,halo))
                    pairs = {}
                    for name,(fr,fz) in models.items():
                        if np.any(fz<0):
                            raise ValueError("Non-restoring force in pressure window")
                        gravity = np.average(fr,axis=1,weights=weights/z)
                        required = fz@weights
                        reference = results[-1]["radial"][name]["column_16h"]["speed_kms"]
                        np.testing.assert_allclose(gravity[subset],np.square(reference),rtol=1.e-10)
                        pairs[name] = gravity,required
                    baryons = (np.average(br,axis=1,weights=weights/z),bz@weights)
                    sphere = (baryons,*radial.sphere_basis(grid_r,z,weights))
                    results[-1]["balance"] = evaluate(grid_r,density,table,pairs,profile["weights"],sphere=sphere)
                    results[-1]["balance"]["baryons"] = dict(gravity_v2=baryons[0].tolist(),
                                                               required_dispersion2=baryons[1].tolist())
                    frozen = results[-1]["balance"]["spherical_support"]["window_weights"]
                    projected.append(((h,box,mesh),np.concatenate(pairs["qumond"]),
                                      np.concatenate(baryons),sphere[2],frozen))
    report = dict(radii_kpc=r.tolist(),iorio_vd_kms=vd.tolist(),iorio_err_kms=err.tolist(),settings=results)
    if balance:
        ops = [kernels(grid_r,density,grid_r[subset],width*4040*np.pi/648000) for width in (30,60)]
        mass,pressure = (np.vstack(items) for items in zip(*ops))
        heights = sorted({key[0] for key,*_ in projected})
        if len(heights)!=2 or len(projected)!=2*len(GRIDS):
            raise ValueError("Missing height or grid")
        groups = {str(h):[case for case in projected if case[0][0]==h] for h in heights}
        groups["both"] = projected
        report["common_projection"] = {key:common_projection(mass,pressure,table[3:24],group)
                                       for key,group in groups.items()}
    if column:
        report["spherical_grid_ranges"] = []
        report["joint_pressure"] = []
        for h in sorted({row["height_kpc"] for row in results}):
            group = [row for row in results if row["height_kpc"]==h]
            if [(row["box_kpc"],row["mesh"]) for row in group]!=list(GRIDS):
                raise ValueError("Incomplete vertical grid comparison")
            report["joint_pressure"].extend(radial.joint_pressure(group,profile["observations"],r,profile["weights"]))
            columns = [row["spherical_column"] for row in group]
            for cell in sorted({row["cell_kpc"] for row in group}):
                z,weights = quadrature(h,cell)
                bounds = radial.grid_sphere(r,z,weights,columns)
                report["spherical_grid_ranges"].append(dict(height_kpc=h,quadrature_cell_kpc=cell,**bounds))
    return report


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--column",action="store_true")
    parser.add_argument("--balance",action="store_true")
    parser.add_argument("--pressure-only",action="store_true")
    parser.add_argument("--joint-halo",action="store_true")
    args = parser.parse_args()
    main(args.column,args.balance,args.pressure_only,args.joint_halo)
