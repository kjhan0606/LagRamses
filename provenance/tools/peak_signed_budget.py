"""Account for signed density and velocity correlations in the actual z=99 inputs."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.fft import rfftn, irfftn
from scipy.spatial import cKDTree

from lcdm_g434_trace_density import grid
from qumond_parent_spectra import spline
from peak_z9_peaks import locate, N

dk = 2*np.pi/100
freq = np.rint(np.fft.fftfreq(N)*N).astype(int)
axes = [np.arange(N//2+1)[None,None,:], freq[None,:,None], freq[:,None,None]]
s = sum(x*x for x in axes)
nyquist = (axes[0] == N//2) | (axes[1] == -N//2) | (axes[2] == -N//2)
weight = np.where((axes[0] == 0) | (axes[0] == N//2), 1., 2.)
weight = np.broadcast_to(weight, s.shape)
use = (s != 0) & ~nyquist
assert weight[use].sum() == (N-1)**3-1
shell = np.arange(s.max()+1)
k = dk*np.sqrt(shell[1:])
meta = json.loads(Path("reference/normalization.json").read_text())
tf = [np.loadtxt(f"reference/{b}/transfer_z99.dat") for b in "ql"]


def binned(x):
    return np.bincount(s.ravel(), weights=(weight*x).ravel(), minlength=len(shell))


def seed():
    with open("reference/wnoise_0008.bin","rb") as f:
        np.testing.assert_equal(np.fromfile(f,"<i4",3),[N]*3)
        white = np.fromfile(f,"<f8").reshape((N,)*3)
    np.testing.assert_equal(white,np.random.default_rng([20261218,293,0]).standard_normal(white.shape))
    return rfftn(white.T, norm="ortho")


def inputs(label):
    for b, om in (("q",.0493017),("l",.315)):
        x, origin = grid(Path(b,"ic8",label),99,8,box_mpc_h=100.,omega_m=om)
        assert not origin.any() and x.shape == (N,)*3 and np.isfinite(x).all()
        y = x.astype(float)
        yield y - y.mean()


def peak_stats(noise, coeff, archived):
    # The sign-only intervention preserves every included Fourier magnitude.
    positions, result = {}, {}
    for i, b in enumerate("ql"):
        for j, sign in enumerate("ql"):
            name = b + sign
            signed = np.copysign(abs(coeff[i]), coeff[j])
            modes = noise*signed[s]
            modes[~use] = 0
            delta = irfftn(modes,norm="forward").T
            assert delta.min() > -1
            pos, val = locate(1+delta)
            positions[name] = pos
            result[name] = dict(count=len(pos), rms=float(delta.std()), max_contrast=float(val[0]-1))
            if i == j:
                data = archived[b+"_xyz"]
                same = np.intersect1d(np.ravel_multi_index(pos.T,(N,)*3),
                                      np.ravel_multi_index(data.T,(N,)*3))
                result[name]["exact_vs_files"] = len(same)
                result[name]["file_count"] = len(data)
        np.testing.assert_allclose(result[b+"q"]["rms"],result[b+"l"]["rms"],rtol=1.e-12)
    for a,b in (("qq","ql"),("ll","lq"),("qq","ll"),("ql","ll"),("qq","lq")):
        p, q = positions[a], positions[b]
        da = cKDTree(p,boxsize=N).query(q,k=2)[0]
        db,j = cKDTree(q,boxsize=N).query(p,k=2)
        isolated = (db[:,0]<=4) & (db[:,1]>4) & (da[j[:,0],1]>4)
        result[a+"_"+b] = dict(exact=int((db[:,0]==0).sum()), unique4=int(isolated.sum()))
    np.savez_compressed("swaps.npz",**positions)
    return result


def measure(noise, column, names, scales):
    basis = np.sqrt(meta["force_pnorm"]*dk**3*k**meta["nspec"])
    coeff = [np.r_[0.,basis*spline(t,column,k)*scale/(k**2 if column==11 else 1.)]
             for t,scale in zip(tf,scales)]
    # Model moments per integer squared wavenumber. Sum all components
    # before normalizing the velocity dot product.
    mass = binned(np.where(use,abs(noise)**2,0.))
    if column==11:
        mass *= shell*dk**2
    predicted = np.array([mass*coeff[i]*coeff[j] for i,j in ((0,0),(1,1),(0,1))])
    measured = np.zeros_like(predicted)
    real, all_lattice = np.zeros(3), np.zeros(3)
    error = {}
    for component, label in enumerate(names):
        x,y = inputs(label)
        real += [np.mean(x*x),np.mean(y*y),np.mean(x*y)]
        a,b = rfftn(x,norm="forward"), rfftn(y,norm="forward")
        del x,y
        for i,v in enumerate((a,b)):
            forecast = noise*coeff[i][s]
            if column == 11:
                forecast *= 1j*dk*axes[component]
            residual = np.where(use, abs(forecast-v)**2, 0.)
            err = np.sqrt((residual*weight).sum()/(np.where(use,abs(v)**2,0.)*weight).sum())
            error["ql"[i]+"_"+label] = float(err)
            assert err < 1.e-5, (label,i,err)
        for m,term in enumerate((abs(a)**2,abs(b)**2,(a*b.conj()).real)):
            all_lattice[m] += (weight*term).sum()
            measured[m] += binned(np.where(use,term,0.))
    np.testing.assert_allclose(real,all_lattice,rtol=1.e-11,atol=0)
    total = measured.sum(axis=1)
    reference = predicted.sum(axis=1)
    np.testing.assert_allclose(total,reference,rtol=2.e-5,atol=0)
    def norm(v):
        return np.sqrt(v[0]*v[1])
    def corr(v):
        return float(v[2]/norm(v))
    matched = float(abs(predicted[2]).sum()/norm(reference))
    signed = corr(reference)
    # Check the decomposition against the squared distance of normalized
    # unsigned spectral amplitudes and the sum over opposite signs.
    mismatch = .5*np.sum((np.sqrt(predicted[0]/reference[0])-np.sqrt(predicted[1]/reference[1]))**2)
    opposite = -2*predicted[2, predicted[2]<0].sum()/norm(reference)
    np.testing.assert_allclose([1-matched,matched-signed],[mismatch,opposite],atol=1.e-13)
    result = dict(real_space=corr(real), file_modes=corr(total), signed_prediction=signed,
                  common_sign=matched, spectral_shape_loss=mismatch, opposite_sign_loss=opposite,
                  omitted_variance=(1-total[:2]/real[:2]).tolist(), rms=np.sqrt(real[:2]).tolist(),
                  relative_field_errors=error)
    rows = []
    for lo,hi in ((1,4),(4,8),(8,16),(16,32),(32,64),(64,128),(128,222)):
        take = (shell>=lo**2)&(shell<hi**2)
        p = predicted[:,take].sum(axis=1)
        v = measured[:,take].sum(axis=1)
        rows.append(dict(field="density" if column==2 else "velocity",lower=lo,upper=hi,
                         q_variance_fraction=v[0]/total[0],l_variance_fraction=v[1]/total[1],
                         measured_r=corr(v),predicted_r=corr(p),contribution=v[2]/norm(total),
                         unsigned_contribution=abs(predicted[2,take]).sum()/norm(reference)))
    np.testing.assert_allclose([sum(r[t] for r in rows) for t in
        ("q_variance_fraction","l_variance_fraction","contribution","unsigned_contribution")],
        [1,1,corr(total),matched],atol=1.e-12,rtol=0)
    return result,rows,coeff


if __name__ == "__main__":
    noise = seed()
    density,rows,coeff = measure(noise,2,["ic_deltab"],[1.,1.])
    prior = json.loads(Path("previous.json").read_text())
    np.testing.assert_allclose(density["real_space"],prior["correlation"],rtol=1.e-12,atol=0)
    with np.load("initial.npz") as past:
        peaks = peak_stats(noise,coeff,past)
    velocity,extra,_ = measure(noise,11,["ic_velb"+x for x in "xyz"],
                             [meta["velocity_factor_km_s_per_Mpc_h"],meta["lcdm_velocity_factor"]])
    with open("bands.csv","w") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows+extra)
    print(json.dumps(dict(density=density,velocity=velocity,peaks=peaks),indent=2,allow_nan=False))
