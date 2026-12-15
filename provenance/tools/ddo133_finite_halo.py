"""Realize the free moments using a finite core and a truncated r^-2 tail."""
from pathlib import Path
import sys

import numpy as np
from ddo133_quadrupole import A, KPC, VIEWS, modes, basis, solve, read, write_csv


def main(base, out):
    out.mkdir()
    parent = base/"ddo133_zone_test_1754941/products"
    limits = read(parent/"bounds.csv")
    r = A*KPC
    rows, profiles = [], []
    with np.load(parent/"witness.npz") as archive, np.load(base/"ddo133_remap_1754481/products/fields.npz") as src:
        np.testing.assert_array_equal(src["angles"], VIEWS)
        for k, (gp, qp) in enumerate(src["planes"]):
            g, N = modes(gp)
            q, F = modes(qp)
            target = F[2]-N[2]
            e, v, den = solve(r, g*r, np.sqrt(q*r), False)
            assert e == 0 and den.min() > 0
            gm = r*(v**2-g*r)
            np.testing.assert_allclose(np.cumsum(den*np.diff(np.r_[0.,r**3])), gm, rtol=1e-10)
            B = basis(r, den, len(r)-1)
            # Density 3D/(4 pi G), D = den[0] in core and D = den[-1]*(Rmax/s)^2 outside.
            # Integrate D*s^4 ds inside and D/s ds outside independently of the fit.
            x, weight = np.polynomial.legendre.leggauss(32)
            core = .6*den[0]*r[0]/2*(weight@((1+x)*r[0]/2)**4)
            outer = .6*den[-1]/2*(weight@((3+x)/2)**-3)
            np.testing.assert_allclose([core,outer],[.12*gm[0]*r[0]**2,.225*den[-1]])
            T = np.column_stack([np.r_[-3/r**4,2j/r**4]*core, np.r_[2*r,2j*r]*outer])
            for cap in (.3,1.):
                arr = archive[f"v{k}_cap{int(100*cap)}"]
                c = arr[:146]
                ext = arr[146:148]/[core,outer]
                w = arr[148:]
                gap = lambda z: np.linalg.norm(target-B@c-(T@z).reshape(target.shape))/np.linalg.norm(target)
                row, = [a for a in limits if int(a["view"])==k and float(a["cap"])==cap]
                np.testing.assert_allclose(gap(ext), float(row["upper"]), atol=1e-12)
                np.testing.assert_allclose(T.conj().T@w,0,atol=1e-7)
                M = B.reshape(294,-1)
                lower = (np.vdot(w,target.ravel()).real-cap*abs(M.conj().T@w).sum())/np.linalg.norm(target)
                np.testing.assert_allclose(lower,float(row["lower"]),atol=1e-12)
                clipped = ext/np.maximum(1,abs(ext)/cap)
                all_c = np.r_[clipped[0],c,clipped[1]]
                assert max(abs(all_c)) <= cap+1e-12
                rows.append(dict(view=k,cap=cap,core_needed=abs(ext[0]),tail_needed=abs(ext[1]),
                    annulus_peak=max(abs(c)),min_density_ratio=1-max(abs(all_c)),
                    free_gap=gap(ext),finite_gap=gap(clipped),tail_mass_over_enclosed=3*den[-1]*r[-1]**3/gm[-1]))
                for i, (lo,hi,z,D) in enumerate(zip(np.r_[0,r],np.r_[r,2*r[-1]],all_c,np.r_[den,den[-1]])):
                    profiles.append(dict(view=k,cap=cap,lo=lo,hi=hi,D=D,power=-2 if i==147 else 0,
                                         real=z.real,imag=z.imag))
    write_csv(out/"finite.csv",rows)
    write_csv(out/"density.csv",profiles)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
