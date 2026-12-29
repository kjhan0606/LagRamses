"""Check the gas energy and angular momentum budget, and separate D into two terms."""
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

from iv_live import (A0, DX, N, R, X, FIELDS, read_live_fields, read_grafic,
                     stellar_density, fast_poisson, discrete_phantom_density, fourth_order_force)


def budget(u):
    rho,mx,my,mz,E = u
    assert np.isfinite(u).all() and rho.min()>0
    bulk = .5*(mx*mx+my*my+mz*mz)/rho
    internal = E-bulk
    assert internal.min()>0
    Lz = X[:,None,None]*my-X[None,:,None]*mx
    return dict(gas=E.mean(),kinetic=bulk.mean(),thermal=internal.mean(),
                Lz=Lz.mean(),mass=rho.mean())


def potential(source,branch):
    def solve(rhs):
        return fast_poisson(rhs,DX,2)
    if branch=="halo":
        data = np.loadtxt("halo_density_code.dat",skiprows=1)
        radii = np.sqrt(X[:,None,None]**2+X[None,:,None]**2+X**2)
        return solve(source+np.interp(radii,*data.T,right=0.))
    field = fourth_order_force(solve(source),DX)
    ph = discrete_phantom_density(field,DX,A0,[0,0,A0*FIELDS[branch]])
    return solve(source+ph)


def compare(u0,base,stars,m):
    folder = Path(m)
    gas,_,_,_,_ = read_live_fields(folder/"output_00001/data_00001.h5",m)
    final = budget(gas)
    drho = gas[0]-u0[0]
    # Integral of phi d(rho) along a straight interpolation of the
    # density endpoints. This does not reconstruct the actual path.
    integrand = []
    for x in (0.,.25,.50,.75,1.):
        phi = potential(stars+u0[0]+x*drho,m)
        integrand.append(float(np.mean((phi-phi.mean())*drho)))
    coarse = np.dot(integrand,[1,0,4,0,1])/6
    fine = np.dot(integrand,[1,4,2,4,1])/12
    if m=="halo":
        np.testing.assert_allclose(fine,.5*(integrand[0]+integrand[-1]),atol=1.e-16,rtol=1.e-10)
    change = final["gas"]-base["gas"]
    scale = base["gas"]
    econs = re.findall(r"Main step=.*?econs=\s*(\S+)",(folder/"run.log").read_text())
    assert econs
    return dict(initial=base,final=final,last_econs=float(econs[-1]),
                Lz_fraction=final["Lz"]/base["Lz"]-1.,
                gas_change=change/scale,kinetic_change=(final["kinetic"]-base["kinetic"])/scale,
                thermal_change=(final["thermal"]-base["thermal"])/scale,
                field_work_estimate=-fine/scale,quadrature_difference=(coarse-fine)/scale,
                residual=(change+fine)/scale)


def split(m,epoch):
    folder = Path(m)
    with (folder/(epoch+".csv")).open() as f:
        rings = list(csv.DictReader(f))
    def diff(x):
        return np.log10(x[-3:]).mean()-np.log10(x[:3]).mean()
    def arr(k):
        return np.array([float(a[k]) for a in rings])
    np.testing.assert_allclose(arr("radius_kpc"),R,rtol=1.e-13,atol=0)
    bar = arr("gbar")
    terms = dict(log_rotation=diff(arr("rotation")),log_gravity=diff(arr("gravity")),
                 minus_log_ref=-diff(bar/(-np.expm1(-np.sqrt(bar/1.2e-10)))))
    reference = json.loads((folder/"report.json").read_text())[epoch]
    for k in ("rotation","gravity"):
        d = terms["log_"+k]+terms["minus_log_ref"]
        np.testing.assert_allclose(d,reference[k]["D_dex"],atol=2.e-13,rtol=0)
        terms["D_"+k] = d
    return terms


if __name__=="__main__":
    rho,vx,vy,vz,p = [read_grafic(Path("ic/ic_"+s),N) for s in "duvwp"]
    u0 = np.array([rho,rho*vx,rho*vy,rho*vz,1.5*p+.5*rho*(vx**2+vy**2+vz**2)])
    base = budget(u0)
    star = stellar_density(N,json.loads(Path("seed.json").read_text()))
    models = list(FIELDS) if sys.argv[1]=="all" else ["weak"]
    data = {m:compare(u0,base,star,m) for m in models}
    Path("budget.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    rows = []
    for epoch in ("initial","final"):
        weak = split("weak",epoch)
        for m in models[1:] or ["weak"]:
            values = split(m,epoch)
            rows.append(dict(epoch=epoch,branch=m,reference="weak",
                             **{k:values[k]-weak[k] for k in weak}))
    with open("terms.csv","x",newline="") as f:
        out = csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
