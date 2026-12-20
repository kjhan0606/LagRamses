"""DDO 154 controlled disc experiment at equal Newtonian accelerations."""
import json
from pathlib import Path

import numpy as np
from ddo154_gas_fixed import operator, moments, base, conversion, angles, gas, stars, sigma, source, UNITS_TIME_S
from ddo154_gas_structure import solve_disc

# Use the six previously tested smooth modes. Keep the gas mass and first
# radial moment exactly fixed on the design mesh as well as in ideal annuli.
data = np.genfromtxt('directions.csv', delimiter=',', names=True)
width = base.table[:,11]*conversion
D = []
for k in range(2,8):
    rows = data[(data['mode']==k)&(data['sign']==1)]
    np.testing.assert_array_equal(rows['angle'],angles)
    np.testing.assert_allclose(rows['sigma']*conversion,sigma,rtol=1e-10,atol=0)
    np.testing.assert_allclose(rows['width']*conversion,width,rtol=1e-10,atol=0)
    D.append(rows['delta']*conversion)
# Orthonormal coordinates in units of the reported widths.
basis, tri = np.linalg.qr(np.array(D).T/width[:,None])
assert np.linalg.matrix_rank(tri)==6
basis = width[:,None]*basis
basis[[0,1,-2,-1]]=0
ii,jj = np.array(base.pairs).T


def design(star,mat,W):
    # Minimise the squared scaled changes subject to equal ring medians
    # in both pairs. Re-evaluate the active azimuths at each iterate.
    s = sigma.copy()
    for it in range(40):
        sample = star+mat@s
        med = np.median(sample,axis=1)
        if np.max(abs(med[jj]-med[ii]))<1e-10:
            break
        select = np.arange(len(star))[:,None], np.argsort(sample,axis=1)[:,31:33]
        jac = mat[select].mean(axis=1)
        intercept = star[select].mean(axis=1)+jac@sigma
        C = np.vstack([W,jac[jj]-jac[ii]])@basis
        rhs = np.r_[0.,0.,intercept[ii]-intercept[jj]]
        scale = np.linalg.norm(C,axis=1)
        coef,_,rank,_ = np.linalg.lstsq(C/scale[:,None],rhs/scale,rcond=None)
        assert rank==4
        s = sigma+basis@coef
    else:
        raise AssertionError('unstable azimuthal ordering')
    assert s.min()>0
    np.testing.assert_array_equal(s[[0,1,-2,-1]],sigma[[0,1,-2,-1]])
    np.testing.assert_allclose(W@s,W@sigma,rtol=1e-12,atol=0)
    return s,it


def speed_difference(a,i,j):
    return np.sqrt(a[j]/base.scale[j])-np.sqrt(base.r[j]/base.r[i])*np.sqrt(a[i]/base.scale[i])


rows,profiles = [],[]
# Design at 62.5 pc. Reuse the exact same profile on the 125 pc grid.
W = moments(512,1/1024)
for h in base.heights:
    contract = dict(source,gas_exp_scaleheight_code=h/64)
    star,mat = operator(512,1/1024,contract)
    np.testing.assert_allclose(np.median(star+mat@sigma,axis=1),base.A[h,(64,1024)][0],rtol=2e-9,atol=0)
    for ml in (.5,.3,.7):
        s,iterations = design(star*(ml/.5),mat,W)
        e = (s-sigma)/width
        args = dict(h=h,ml=ml,iterations=iterations,max_width=max(abs(e)),norm_width=np.linalg.norm(e),
                    mass_moved=(W[0]@abs(s-sigma))/(2*(W[0]@sigma)))
        print(args,flush=True)
        for k,r in enumerate(angles):
            profiles.append(dict(h=h,ml=ml,r=r,original=sigma[k]/conversion,adjusted=s[k]/conversion,scaled=e[k]))
        trial = gas.copy()
        trial[:-1,1] = s.repeat(2)
        for mesh in (512,1024):
            masses,vb,vq = solve_disc(stars,trial,contract,ml,mesh//2,base.r,UNITS_TIME_S,4,dx=1/mesh)
            b,q = np.square([vb,vq])*base.scale
            assert np.isfinite([b,q]).all() and min(b)>0 and min(q)>0
            empirical = b/(-np.expm1(-np.sqrt(b/120)))
            if mesh==1024:
                np.testing.assert_allclose(b,np.median(star*(ml/.5)+mat@s,axis=1),rtol=2e-9,atol=0)
                np.testing.assert_allclose(b[ii],b[jj],rtol=2e-9,atol=0)
            for i,j in base.pairs:
                halo = [speed_difference(b+d,i,j) for d in base.dark.values()]
                rows.append(dict(**args,mesh=mesh,inner=base.angles[i],outer=base.angles[j],
                           bi=b[i],bo=b[j],offset=np.log10(b[j]/b[i]),qi=q[i],qo=q[j],
                           U_Q=speed_difference(q,i,j),U_emp=speed_difference(empirical,i,j),
                           U_NFW_min=min(halo),U_NFW_max=max(halo)))

assert len(rows)==24
base.write_csv("experiments.csv",rows)
base.write_csv("profiles.csv",profiles)
fine = [r for r in rows if r['mesh']==1024]
coarse = [r for r in rows if r['mesh']==512]
summary = dict(max_width=max(r["max_width"] for r in fine),max_mismatch_dex=max(abs(r['offset']) for r in fine),
               max_mesh_shift=max(abs(r['U_Q']-s['U_Q']) for r,s in zip(fine,coarse,strict=True)),
               span={k:base.span([r[k] for r in fine]) for k in ("mass_moved","U_Q","U_emp","U_NFW_min","U_NFW_max")})
Path("summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("DDO154_EQUAL_VERIFIED")
