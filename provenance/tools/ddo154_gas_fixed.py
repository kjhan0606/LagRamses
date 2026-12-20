"""Hold the Newtonian ring accelerations fixed while smoothing DDO 154 H I."""
import json
from pathlib import Path

import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates

from ddo154_gas_structure import (D, I, angles, base, conversion, disc_source, field,
                                   free, gas, moments, sigma, source, stars, UNITS_TIME_S)
from ngc2403_fr02_periodic_boxes import KPC_CM

centres = np.unique(base.pairs)
assert base.angles[centres].tolist() == [150, 180, 240, 270]


def green(n, dx, height):
    # Evaluate the vertical part of the discrete 3D inverse at the first z cell.
    z = np.exp(-np.arange(n)*dx/height)*(-np.expm1(-dx/height))/(2*dx)
    unit = np.zeros(n)
    unit[0] = 1
    w = fft.dct(z, norm="ortho")*fft.dct(unit, norm="ortho")
    eigen = -4*np.sin(np.pi*np.arange(n)/(2*n))**2/dx**2
    xy = eigen[:,None]+eigen
    answer = np.empty_like(xy)
    for j in range(0,n,16):
        den = xy[j:j+16,:,None]+eigen
        if j == 0:
            den[0,0,0] = np.inf
        answer[j:j+16] = np.sum(w/den, axis=2)*4*np.pi
    return answer


def operator(n, dx, contract):
    x = (np.arange(n)+.5)*dx
    R = np.hypot(x[:,None], x)
    L = contract["unit_length_cm"]
    theta = 2*np.pi*np.arange(64)/64
    dirs = np.array([np.cos(theta), np.sin(theta)])
    points = n-.5+base.r[None,:,None]*KPC_CM*dirs[:,None,:]/(L*dx)

    def sample(s, G):
        plane = fft.idctn(fft.dctn(s, norm="ortho")*G, norm="ortho")
        phi = np.pad(plane, ((n,0),(n,0)), mode="symmetric")
        acc = np.zeros((len(base.r),64))
        for axis, direction in enumerate(dirs):
            g = (8*(np.roll(phi,-1,axis)-np.roll(phi,1,axis))
                 -np.roll(phi,-2,axis)+np.roll(phi,2,axis))/(12*dx)
            acc += direction*map_coordinates(g,points,order=1,mode="grid-wrap")
        return acc*(L/UNITS_TIME_S**2)*1e10   # 10^-12 m/s^2

    star = sample(np.interp(R,*stars.T,right=0),green(n,dx,contract["star_exp_scaleheight_code"]))
    G = green(n,dx,contract["gas_exp_scaleheight_code"])
    columns = []
    for e in I:
        columns.append(sample(np.interp(R,gas[:,0],np.r_[e.repeat(2),0]),G))
    return star, np.stack(columns,axis=-1)


def constrained(W, star, mat, strength):
    # Resolve the two central order statistics on each ring at each iteration.
    # The active azimuths can change, so a single linearization need not suffice.
    star, mat = star[centres], mat[centres]
    target = np.median(star+mat@sigma,axis=1)
    A = D@free
    normal = np.eye(A.shape[1])+strength*A.T@A
    rhs = -strength*A.T@(D@sigma)
    s = sigma.copy()
    for it in range(24):
        active = np.argsort(star+mat@s, axis=1)[:,31:33]
        select = np.arange(len(target))[:,None], active
        jac = mat[select].mean(axis=1)
        C = np.vstack([W,jac])@free
        b = np.r_[0.,0.,target-star[select].mean(axis=1)-jac@sigma]
        scales = np.linalg.norm(C,axis=1)
        C /= scales[:,None]
        system = np.block([[normal,C.T],[C,np.zeros((len(b),len(b)))]])
        c = np.linalg.solve(system,np.r_[rhs,b/scales])
        s = sigma+free@c[:A.shape[1]]
        if np.max(abs(np.median(star+mat@s,axis=1)-target))<1.e-11:
            break
    else:
        raise ValueError("Unresolved median on one of the constrained rings")
    assert min(s)>0
    np.testing.assert_array_equal(s[[0,1,-2,-1]],sigma[[0,1,-2,-1]])
    np.testing.assert_allclose(W@s,W@sigma,rtol=5e-14,atol=0)
    assert base.norm(D@s)<base.norm(D@sigma)
    return s, it+1


def run():
    fields, profiles, scores, tests = [], [], [], []
    for box,mesh in base.grids:
        n,dx = mesh//2,box/(64.*mesh)
        W = moments(n,dx)
        for h in base.heights:
            print(box,mesh,h,flush=True)
            ref = base.A[h,(box,mesh)]
            contract = dict(source,gas_exp_scaleheight_code=h/64)
            _,mass = disc_source(stars,gas,contract,.5,n,dx=dx)
            star,mat = operator(n,dx,contract)
            before = np.median(star+mat@sigma,axis=1)
            np.testing.assert_allclose(before,ref[0],rtol=1.e-9)
            sm,it = constrained(W,star,mat,16)
            actual,trial = field(sm,contract,n,dx)
            np.testing.assert_allclose(actual,mass,rtol=5.e-14,atol=0)
            after = np.median(star+mat@sm,axis=1)
            np.testing.assert_allclose(after,trial[0],rtol=1.e-9)
            err = float(np.max(abs(trial[0,centres]/ref[0,centres]-1)))
            assert err<1.e-9
            db,dq = ref-trial
            moved = float(W[0]@abs(sm-sigma)/(2*W[0]@sigma))
            args = dict(box=box,mesh=mesh,height=h)
            tests.append(dict(**args,active_iterations=it,max_relative_shift=err,
                mass_moved=moved,roughness_ratio=base.norm(D@sm)/base.norm(D@sigma),
                max_operator_error=float(np.max(abs(np.stack([before,after])-np.stack([ref[0],trial[0]])))),
                response_gap=(base.P@(dq-db)).tolist(),
                delta_Q=(base.P@dq).tolist(),delta_N=(base.P@db).tolist(),
                q_before=(base.P@ref[1]).tolist(),q_after=(base.P@trial[1]).tolist()))
            for a,g0,g1 in zip(angles,sigma,sm,strict=True):
                profiles.append(dict(**args,arcsec=a,original=g0/conversion,smoothed=g1/conversion))
            for a,b,q,x,y in zip(base.angles,*ref,db,dq,strict=True):
                fields.append(dict(**args,arcsec=a,baryon=b,qumond=q,delta_b=x,delta_q=y))
            for corr in ("diagonal","exponential_1kpc"):
                obs,T,C = base.measurements["circular",corr,"matched"]
                for key,dark in base.dark.items():
                    full = T@(ref[1]-ref[0]-dark)
                    reduced = T@(trial[1]-trial[0]-dark)
                    response = T@(dq-db)
                    np.testing.assert_allclose(full-reduced,response,rtol=0,atol=1.e-12)
                    scores.append(dict(**args,corr=corr,halo=str(key),
                        response=base.norm(response),full=base.norm(full),smooth=base.norm(reduced),
                        fractional_drop=1-(reduced@reduced)/(full@full),
                        delta_Q=base.norm(T@dq),delta_N=base.norm(T@db),
                        Q_gain=base.norm(T@(obs-trial[1]))**2-base.norm(T@(obs-ref[1]))**2,
                        N_gain=base.norm(T@(obs-trial[0]-dark))**2-base.norm(T@(obs-ref[0]-dark))**2))
    assert len(scores)==288 and len(fields)==96
    for filename,rows in (("profiles",profiles),("forces",fields),("scores_fixed",scores)):
        base.write_csv(filename+".csv",rows)
    fine = [v for v in scores if v["box"]==64 and v["mesh"]==1024]
    ranges = {k:base.span([p[k] for p in fine]) for k in
              ("full","smooth","response","fractional_drop","delta_Q","delta_N","Q_gain","N_gain")}
    Path("summary.json").write_text(json.dumps(dict(checks=tests,fine=ranges),indent=2,allow_nan=False)+"\n")
    print("DDO154_FIXED_GAS_VERIFIED")


if __name__=="__main__":
    run()
