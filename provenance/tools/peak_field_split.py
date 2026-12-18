"""Compare the incremental QUMOND response with a uniform-field approximation."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import set_workers

from peak_embedded import COPIES, inward, short_modes
from peak_external_field import N, solve, wave


def evaluate(short, run):
    # Solve the short-period problem once per local uniform vector. Spatially
    # repeating it is equivalent to the tiled projection at the same mesh size.
    n = run["n"]//COPIES
    stride = N//n
    g = [v[::stride,::stride,::stride] for v in short]
    k,k2 = wave(n)
    def uniform(ext):
        return inward(solve(g,ext,k,k2),run["n"])
    zero = uniform(np.zeros(3))
    np.testing.assert_allclose(zero,run["q_short"],rtol=1.e-10,atol=0)
    rows = []
    for data in run["rows"]:
        short_response = data["q_total"]-data["q_long"]
        approx = uniform(data["long_at_target"])
        rows.append(dict(seed=data["seed"],sign=data["sign"],long_norm=float(np.linalg.norm(data["long_at_target"])),
                         net=data["q_total"],newton=data["newton_total"],increment=short_response,
                         fraction=short_response/zero,uniform=approx,relative_error=(approx-short_response)/short_response,
                         predicted_net=approx+data["q_long"]))
    fractions = [d["fraction"] for d in rows]
    return dict(rows=rows,minimum=min(fractions),maximum=max(fractions),
                outward=sum(d["net"]<0 for d in rows),
                newton_outward=sum(d["newton"]<0 for d in rows),
                sign_mismatch=sum(d["net"]*d["newton"]<0 for d in rows),
                predicted_sign_error=sum(d["predicted_net"]*d["net"]<0 for d in rows),
                worst_uniform=max(abs(d["relative_error"]) for d in rows))


def main(root,path):
    short = short_modes(root)
    report = json.loads(path.read_text())
    result = {key:evaluate(short,report[key]) for key in ("coarse","fine")}
    lookup = {(r["seed"],r["sign"]):r for r in result["coarse"]["rows"]}
    changes = []
    for fine in result["fine"]["rows"]:
        coarse = lookup[fine["seed"],fine["sign"]]
        for field in ("newton","long_norm"):
            np.testing.assert_allclose(fine[field],coarse[field],atol=1.e-14,rtol=0)
        changes.append({key:abs(coarse[key]/fine[key]-1) for key in ("net","increment","fraction")})
    result["changes"] = changes
    for key in ("coarse","fine"):
        print(key,{k:v for k,v in result[key].items() if k!="rows"},file=sys.stderr)
    print(changes,file=sys.stderr)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    with set_workers(1):
        main(*map(Path,sys.argv[1:]))
