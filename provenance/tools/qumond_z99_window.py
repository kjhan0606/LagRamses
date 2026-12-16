"""Weigh existing z99 transfer differences on cosmological and zoom scales."""
import csv
import math
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import spherical_jn
from probe import H, lattice_shells


def windows(k):
    # R for a Group 434 mass in the LCDM parent, in comoving Mpc/h.
    mass = 1.6151e11
    parent_radius = (3*mass*H/(4*np.pi*2.77537e11*.315))**(1/3)
    for label,r in (("parent_mass_radius",parent_radius),("0.10",.1),("0.025",.025)):
        q = k*r
        yield label,r,(3*spherical_jn(1,q)/q)**2
    yield "cell_scale",0.,np.ones_like(k)


def interpolate(path, x):
    with np.load(path) as f:
        assert f["redshift"].item()==99.
        k = f["q_Mpc_inv"]/H
        data = f["transfer"]
    assert k[0]<=np.exp(x[0]) and k[-1]>=np.exp(x[-1])
    return np.array([CubicSpline(np.log(k),y,bc_type="natural",extrapolate=False)(x) for y in data.T])


def main():
    assert __debug__
    k,count = lattice_shells(4096,25/4096)
    x = np.log(k)
    assert np.isclose(k[0],2*np.pi/25,rtol=1.e-15)
    assert np.isclose(k[-1],np.sqrt(3)*np.pi*4096/25,rtol=1.e-15)
    ref = interpolate("fine/samples.npz",x)
    alt = interpolate("fine_tighter/samples.npz",x)
    coarse = interpolate("coarse_fixed/samples.npz",x)
    assert all(np.isfinite(v).all() for v in (ref,alt,coarse))
    rows = []
    for name,r,weight in windows(k):
        print("Window",name, "radius", r, flush=True)
        for var,power,col in (("density",.965,0),("peculiar_speed",.965-2,1),("newtonian_force",.965-2,0)):
            # aH and 4 pi G a rho are constant between tables at z=99.
            w = count * k**power * weight
            for test,a,b in (("sampling",coarse[col],ref[col]),("tolerance",ref[col],alt[col])):
                spectrum = w*b*b
                delta = w*(a-b)**2
                total = spectrum.sum()
                err2 = delta.sum()
                assert np.isfinite(err2) and total>0.
                high = k>445.75933175420136
                row = dict(window=name,radius_hMpc=r,field=var,case=test,rms=np.sqrt(err2/total),
                           high_variance=spectrum[high].sum()/total,high_error=delta[high].sum()/err2)
                for cut in (16,32,56,112,223,446):
                    keep = k<=cut
                    row[f"rms_with_kmax{cut}"] = np.sqrt(delta[keep].sum()/spectrum[keep].sum())
                    row[f"variance_lost_at{cut}"] = 1.-spectrum[keep].sum()/total
                rows.append(row)
                print(var,test,row["rms"],row["high_variance"],row["high_error"],flush=True)
    assert len(rows)==24
    with Path("windows.csv").open("x") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    main()
