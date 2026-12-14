"""Exact conditional six-ring recovery under a shared additive Gaussian contrast error."""
import argparse
import json
from math import erf, erfc, fsum, sqrt
from pathlib import Path

import numpy as np

from rar_one_pair import compare, fingerprint, freeze
from rar_pair_recovery import unique


def probability(intervals):
    """Standard Gaussian mass of a union. Integrate positive tails without subtracting CDFs near one."""
    merged = []
    for lo,hi in sorted(intervals):
        if lo >= hi:
            continue
        if merged and lo <= merged[-1][1]:
            merged[-1][1] = max(hi,merged[-1][1])
        else:
            merged.append([lo,hi])
    def mass(a,b):
        if a < 1 and b > -1:
            return .5*(erf(b/sqrt(2))-erf(a/sqrt(2)))
        if a < 0:
            a,b = -b,-a
        return .5*(erfc(a/sqrt(2))-erfc(b/sqrt(2)))
    return fsum(mass(a,b) for a,b in merged)


def rates(choice,pred,truth,sigma):
    if not pred["passes_supplied_family"]:
        return dict(qumond=0.,halo=0.,abstain=1.)
    width = pred["half_width_dex"]
    def acceptance(target):
        offsets = [target[k]-truth[k] for k in truth]
        return (max(offsets)-width)/sigma,(min(offsets)+width)/sigma
    q = probability([acceptance(choice["qumond_residual_dex"])])
    h = probability([acceptance(row) for row in pred["halo_residual_dex"].values()])
    if q+h>1+1.e-13:
        raise ValueError("Overlapping class decisions")
    return dict(qumond=q,halo=h,abstain=max(0.,1-q-h))


def forecast(data,lock,family,noise_scale=1.):
    if not np.isfinite(noise_scale) or noise_scale<=0:
        raise ValueError("Invalid noise multiplier")
    if freeze(data)!=lock:
        raise ValueError("Changed selection")
    choice = lock["choice"]
    if choice is None:
        if family is not None:
            raise ValueError("Unexpected family without selected pair")
        return dict(status="no_signed_pair",abstain=1.,lock_sha256=fingerprint(lock))
    pred = compare(data,lock,family)
    sigma = noise_scale*choice["sigma_dex"]
    if not np.isfinite(sigma) or sigma<=0:
        raise ValueError("Invalid contrast noise")
    def score(truth):
        return rates(choice,pred,truth,sigma)
    halo = {k:score(v) for k,v in pred["halo_residual_dex"].items()}
    return dict(status="conditional" if pred["passes_supplied_family"] else "no_registered_clearance",
                lock_sha256=fingerprint(lock),family_sha256=fingerprint(family),
                shared_sigma_dex=sigma,half_width_dex=pred["half_width_dex"],
                qumond=score(choice["qumond_residual_dex"]),halo=halo,
                worst_halo_to_qumond=max(v["qumond"] for v in halo.values()),
                zero_residual=score(dict.fromkeys(data["cases"],0.)),
                scope="Shared Gaussian contrast noise only. No recovery failures or selection uncertainty.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("data","lock","family","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--noise-scale",type=float,default=1.)
    args = parser.parse_args()
    def read(path):
        return json.loads(path.read_text(),object_pairs_hook=unique)
    result = forecast(read(args.data),read(args.lock),read(args.family),args.noise_scale)
    with args.output.open("x") as stream:
        stream.write(json.dumps(result,allow_nan=False,indent=2)+"\n")
