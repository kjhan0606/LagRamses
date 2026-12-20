"""Apply a single halo comparator to held-out examples from all three halo models."""
import sys

import numpy as np
from scipy.special import logsumexp

sys.path.insert(0, ".")
from shape import controls, write

HALOS = ("NFW", "m11i", "m11e")
MODELS = ("Q", *HALOS)


def signals(archive):
    common = np.arange(4096)
    for halo in HALOS:
        common = np.intersect1d(common, archive[halo+"_common"])
    assert len(common) >= 2048
    result = {}
    for halo in HALOS:
        idx = np.searchsorted(archive[halo+"_common"], common)
        q, result[halo] = archive[halo+"_pair"][:, idx]
        if "Q" in result:
            np.testing.assert_allclose(q, result["Q"], rtol=0, atol=1.e-10)
        result["Q"] = q
    return common, np.stack([result[name] for name in MODELS])


def evidence(template, observations):
    norm = -.5 * np.sum(template**2, axis=1)
    dot = observations @ template.T
    return logsumexp(norm+np.logaddexp(dot, -dot), axis=1) - np.log(2*len(template))

def main():
    z = np.load("observed.npz", allow_pickle=False)
    common, raw = signals(z)
    covs, windows = controls(z)
    rng = np.random.default_rng(20261221)
    ref, test = np.split(rng.permutation(len(common))[:2048], 2)
    assert not np.intersect1d(common[ref], common[test]).size
    print(len(common), "common original draws", flush=True)
    sign = rng.choice([-1., 1.], (1024, 1))
    rows, summaries = [], []
    for name, w in windows.items():
        cov = np.mean([c for t,c in covs.items() if t != name], axis=0)
        noise = w[rng.permutation(np.arange(len(test)) % len(w))]
        for start in (0, 1):
            chol = np.linalg.cholesky(cov[start:, start:])
            def whiten(x):
                return np.linalg.solve(chol, x[:, start:].T).T
            templates = [whiten(x[ref]) for x in raw]
            for truth, data in zip(MODELS, raw, strict=True):
                mock = whiten(sign*data[test]+noise)
                ll = np.stack([evidence(x, mock) for x in templates])
                scores = dict(zip(HALOS, ll[1:], strict=True))
                scores["FIRE_pair"] = logsumexp(ll[2:], axis=0) - np.log(2.)
                scores["all_three"] = logsumexp(ll[1:], axis=0) - np.log(3.)
                for hypothesis, pred in scores.items():
                    margin = ll[0] - pred
                    assert np.isfinite(margin).all()
                    rows.append(dict(field=name, rings=3-start, truth=truth, comparator=hypothesis,
                                     Q=(margin > 0).mean(), strong_Q=(margin >= np.log(10.)).mean(),
                                     strong_halo=(margin <= -np.log(10.)).mean()))
    for count in (3, 2):
        for h in scores:
            sub = [r for r in rows if r["rings"] == count and r["comparator"] == h]
            p = {}
            for model in MODELS:
                a = [r for r in sub if r["truth"] == model]
                assert len(a) == 3
                for key in ("Q", "strong_Q", "strong_halo"):
                    p[model+"_"+key] = np.mean([r[key] for r in a])
            avg = np.mean([1-p[t+"_Q"] for t in HALOS])
            summaries.append(dict(rings=count, comparator=h, balanced=(p["Q_Q"]+avg)/2, **p))
    write("cross.csv", rows)
    write("summary.csv", summaries)


if __name__ == "__main__":
    main()
