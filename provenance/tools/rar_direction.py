"""Local acceleration directions from matched off-plane ring medians.

The test permits arbitrary scale radii and positive weights of centered
coaxial uniform oblate spheroids. It is a necessary local test only.
"""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import linprog
from scipy.special import elliprd


def ratio(q):
    """Largest (g_z/z)/(g_R/R) for a uniform oblate spheroid of ratio q."""
    return float(elliprd(1.,1.,q*q)/elliprd(1.,q*q,1.))


def check_kernel():
    for q in (1., .8, .6, .4, .2, .1, .05):
        for u in (0., .13, 2., 120.):
            def component(z):
                def func(t):
                    return 1./((1.+t)*np.sqrt(q*q+t)*(z+t))
                return quad(func, u, np.inf, epsabs=1.e-14, epsrel=1.e-11)[0]
            val = component(q*q)/component(1.)
            direct = elliprd(1+u,1+u,q*q+u)/elliprd(1+u,q*q+u,1+u)
            np.testing.assert_allclose(direct,val,rtol=1.e-9,atol=0.)
            assert 1.-1.e-9 <= val <= ratio(q)+1.e-9
            if not u:
                np.testing.assert_allclose(val,ratio(q),rtol=1.e-9,atol=0.)


def bounds(R,z,X,Y,L):
    # Distance in maximum component norm to X,Y>=0 and zX <= RY <= L zX.
    return np.maximum.reduce((np.zeros_like(X), -X, -Y, (z*X-R*Y)/(R+z), (R*Y-L*z*X)/(R+L*z)))


def check_linear(R,z,X,Y,L):
    m = len(X)
    I = np.eye(m)
    O = np.zeros_like(I)
    D = np.diag(z/R)
    mat = np.block([[I,O],[-I,O],[O,I],[O,-I],[D,-I],[-L*D,I]])
    result = linprog(np.r_[np.zeros(2*m),1.],
                     A_ub=np.c_[mat, -np.r_[np.ones(4*m),np.zeros(2*m)]],
                     b_ub=np.r_[X,-X,Y,-Y,np.zeros(2*m)], bounds=(0,None),
                     method="highs", options={"primal_feasibility_tolerance":1.e-9})
    assert result.success
    return result.fun


def main():
    if not __debug__:
        raise ValueError("Assertions required")
    check_kernel()
    root = Path(__file__).resolve().parents[1]/"results/ngc2403_vertical_grids_1751178"
    fields = []
    for label, sha in (("05","5d67f71e7411b22ad3798dcfc3d6220aa29b87a4e7a583dcefbae87939e90772"),
                       ("07","d4083464c14150eb601a78aff97210c06ebe3d1379b640343a511257f6e08729")):
        path = root/f"grids_ml{label}.json"
        assert hashlib.sha256(path.read_bytes()).hexdigest() == sha
        data = json.loads(path.read_text())
        assert data["ml"]==int(label)/10 and len(data["grids"])==5
        fields.append(data["grids"])
    rows, raw, arrays = [], [], []
    floors = (1., .8, .6, .4, .2, .1)
    for group in zip(*fields, strict=True):
        ref = group[0]
        for k in ("box_kpc","cell_kpc","cylindrical_radii_kpc","heights_kpc","spherical_radii_kpc"):
            assert ref[k]==group[1][k]
        r = np.array(ref["cylindrical_radii_kpc"]).ravel()
        z = np.repeat(ref["heights_kpc"],64)
        s = np.tile(ref["spherical_radii_kpc"],2)
        assert len(r)==128 and min(r)>0
        np.testing.assert_allclose(np.hypot(r,z),s,rtol=1.e-13)
        for iq,Q in enumerate(group):
            for ib,B in enumerate(group):
                def g(k):
                    return (np.array(Q["qumond_"+k+"_m_s2"])-np.array(B["newtonian_"+k+"_m_s2"])).ravel()*1.e11
                X,Y = g("radial"),g("restoring")
                if iq==ib:
                    for v,key in ((X,"even_radial"),(Y,"vertical")):
                        np.testing.assert_allclose(v, np.array(Q[key+"_excess_m_s2"]).ravel()*1.e11,
                                                   rtol=1.e-11,atol=1.e-12)
                key = dict(box=ref["box_kpc"],cell_pc=1000*ref["cell_kpc"],
                           q_ml=(.5,.7)[iq],bar_ml=(.5,.7)[ib])
                tau = (r*Y-z*X)/s
                raw.extend(dict(**key,s=a,R=b,z=c,X=d,Y=e,tau=f) for a,b,c,d,e,f in zip(s,r,z,X,Y,tau))
                all_bounds=[]
                for q in floors:
                    L = ratio(q)
                    floor = bounds(r,z,X,Y,L)
                    if q==1.:
                        np.testing.assert_allclose(floor,np.maximum.reduce((-X,-Y,abs(tau)*s/(r+z))),
                                                    rtol=1.e-11,atol=1.e-12)
                    err = check_linear(r,z,X,Y,L)
                    np.testing.assert_allclose(err,max(floor),rtol=1.e-9,atol=1.e-8)
                    all_bounds.append(floor)
                    for cut in (0.,8.):
                        use = s>=cut
                        j = np.argmax(np.where(use,floor,-1.))
                        rows.append(dict(**key,cut=cut,minimum_q=q,L=L,s=s[j],R=r[j],z=z[j],
                                         floor=floor[j],min_tau=min(tau[use]),max_tau=max(tau[use])))
                arrays.append(np.array(all_bounds))
    A = np.asarray(arrays)
    assert A.shape==(20,6,128) and np.max(np.diff(A,axis=1)) < 1.e-10
    assert len(rows)==240 and len(raw)==2560
    for file, records in (("directions.csv",raw),("bounds.csv",rows)):
        with Path(file).open("x") as f:
            wr=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator="\n")
            wr.writeheader()
            wr.writerows(records)
    # Pick a single physical location for every combination, including crossed
    # stellar normalizations. No combination is allowed to switch the location.
    print("R, z in kpc and component floors in units of 1e-11 m/s^2")
    for cut in (0.,8.):
        for k,q in enumerate(floors):
            w = A[:,k].min(axis=0)
            j = np.argmax(np.where(s>=cut,w,-1.))
            print(cut,q,"minimax",A[:,k,s>=cut].max(axis=1).min(),
                  "one point", w[j],"s",s[j],"R",r[j],"z",z[j])
    for row in rows:
        if row["box"]==128 and row["cell_pc"]==62.5 and row["cut"]==0. and row["minimum_q"] in (1.,.6,.1):
            print(*(row[k] for k in ("q_ml","bar_ml","minimum_q","floor","s","z","min_tau","max_tau")))


if __name__=="__main__":
    main()
