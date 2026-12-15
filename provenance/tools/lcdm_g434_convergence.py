"""Signed z99 density and flow convergence from a common gas-density phase."""
import json
from pathlib import Path
import sys

import numpy as np

from lcdm_g434_mode_pairs import BOX, EDGES, fields, metrics, music_amplitudes, parent_modes, ratios


def compare(data, amplitudes, weights):
    gas = amplitudes["gas_density"]
    if np.any(gas == 0):
        raise ValueError("Gas transfer vanishes in the reference modes")
    phase = data["gas_density"]/gas
    return {key: metrics(data[key],phase*amplitudes[key],weights)
            for key in ("cdm_density","cdm_velocity","gas_velocity")}


def run(root, work="g434"):
    select,weight,radius,k,wave = parent_modes()
    signed,factor = ratios(root,99,k,work=work)
    amplitudes = music_amplitudes(root,k,signed,factor,work=work)
    dc = {}
    measured = fields(root,99,select,wave,dc)
    rows = []
    for lo,hi in zip(EDGES[:-1],EDGES[1:]):
        take = (radius>=lo)&(radius<hi)
        row = compare({m:a[take] for m,a in measured.items()},
                      {m:a[take] for m,a in amplitudes.items()},weight[take])
        rows.append(dict(k_min_h_Mpc=lo*2*np.pi/BOX,k_max_h_Mpc=hi*2*np.pi/BOX,
                         full_mode_count=int(weight[take].sum()),metrics=row))
    ok = all(value["gain"]>0 for row in rows for value in row["metrics"].values())
    print(json.dumps(dict(z=99,reference="ic_deltab",music_vfact=factor,
                          gas_zero_mode=dc,positive_cross_power=ok,shells=rows),allow_nan=False,indent=2))
    if not dc["consistent_with_zero"]:
        raise ValueError("Residual gas mean exceeds the parent storage tolerance")
    if not ok:
        raise ValueError("Nonpositive shell cross power against signed gas-based prediction")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
