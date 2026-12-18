"""Conditional sample-size forecasts for independent copies of a spectral design."""
import numpy as np
from scipy.special import ndtr, ndtri


def forecast(d, prior, rings, method):
    # Matched filter at known sign and nuisance values, common Gaussian covariance.
    # Independent sightlines add squared whitened distances, not distances.
    assert d.shape == (1024,) and np.isfinite(d).all() and d.min() > 0
    rng = np.random.default_rng(1778380)
    info = d*d
    total = np.zeros(16384)
    targets = (("binary80", 0., .5), ("size05", ndtri(.95), 1.), ("one_sided_3sigma", 3., 1.))
    result = []
    for name,z,c in targets:
        need = ((z+ndtri(.8))/c)**2
        result.append(dict(prior=prior,rings=rings,contrast=method,criterion=name,
                           mean_d2=info.mean(),mean_information_n=int(np.ceil(need/info.mean())),
                           n80=0,previous_power=0.,power=0.,mc_se=0.))
    for n in range(1,4097):
        if n == 1:
            total[:] = np.tile(info,16)
        else:
            total += rng.choice(info, size=total.size)
        dist = np.sqrt(total)
        for (_,z,c),row in zip(targets,result,strict=True):
            if row["n80"]:
                continue
            prob = ndtr(c*dist-z)
            avg = prob.mean()
            if n == 1 and c == .5:
                np.testing.assert_allclose(avg,ndtr(d/2).mean(),rtol=1e-12)
            assert avg >= row["power"]
            row.update(previous_power=row["power"],power=avg)
            if avg >= .8:
                row.update(n80=n,mc_se=prob.std(ddof=1)/np.sqrt(len(prob)))
        if all(r["n80"] for r in result):
            return result
    raise ValueError("Power target not reached within 4096 independent draws")
