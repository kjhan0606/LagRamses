"""Does the QUMOND minus Newtonian contrast survive a change of mesh?"""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn, irfftn, set_workers

from check_qumond_cosmo_step import records
from g434_matched_density import snapshot_density
from g434_matched_thermal import N, refmap
from g434_windows import sphere, rms


def timings(tag):
    text = Path(tag+".log").read_text()
    fields = records(text, "RAR_QUMOND_PUBLICATION_V1", 10)
    ends = records(text, "RAR_QUMOND_EVOLVE_END_V1", 5)
    assert len(ends) == 72 and np.all(fields[:,2] == N**3)
    assert (fields[:,4] > 0).any() if tag == "Q" else (fields[:,4] == 0).all()
    return ends[:,:4]


def compare(qz, nz, qu, nu):
    z, u = qz-nz, qu-nu
    dq, dn = qz-qu, nz-nu
    np.testing.assert_allclose(z-u, dq-dn, rtol=1e-10, atol=1e-17)
    return dict(zoom_rms=rms(z), uniform_rms=rms(u), uniform_over_zoom=rms(u)/rms(z),
                q_mesh_rms=rms(dq), n_mesh_rms=rms(dn), mesh_interaction=rms(z-u)/rms(z),
                cosine=np.mean(z*u)/(rms(z)*rms(u)), opposite=np.mean(z*u < 0),
                opposite_zoom_power=np.sum(z[z*u < 0]**2)/np.sum(z**2))


def run():
    np.testing.assert_allclose(timings("Q"), timings("N"), rtol=0, atol=1e-11)
    mask = refmap(Path("mask"))[0].astype(bool)
    assert mask.sum() == 15116 and N == 256
    ref = json.loads(Path("baseline.json").read_text())
    report = {}
    modes = []
    for i, name in enumerate(("Q_zoom","N_zoom","Q_uniform","N_uniform")):
        start, a = snapshot_density(sys.argv[1+2*i])
        end, b = snapshot_density(sys.argv[2+2*i])
        for epoch, h in zip(("start","end"),(a,b)):
            for key, value in ref["Q"][epoch].items():
                np.testing.assert_allclose(h[key], value, atol=0, rtol=1e-10)
        assert np.isfinite(start).all() and np.isfinite(end).all()
        report[name] = dict(start=a, end=b, mask_growth=(1+end[mask].mean())/
                            (1+start[mask].mean())*b["gas_mass_code"]/a["gas_mass_code"]-1)
        modes.append(rfftn(end-start))
        del start, end
    rows = []
    for mass, labels in ref["regions"].items():
        r = (3*int(mass)*.6736/(4*np.pi*2.77536627e11*.0493017))**(1/3)*N/25
        m = int(np.ceil(2*r+.5))
        u = np.arange(-m,m+1)
        edge = np.maximum(abs(u)-.5,0)**2
        support = edge[:,None,None]+edge[None,:,None]+edge < (2*r)**2
        grid = np.zeros(mask.shape)
        grid[np.ix_(u,u,u)] = support
        counts = np.rint(irfftn(rfftn(mask.astype(float))*rfftn(grid))).astype(int)
        grid[np.ix_(u,u,u)] = sphere(r,u,8)[0]-sphere(2*r,u,8)[0]
        w = rfftn(grid).conj()
        w[0,0,0] = 0
        fields = [irfftn(f*w) for f in modes]
        for label, select in (("box",slice(None)),("mask",mask),("inside",counts == support.sum()),
                              ("edge_in",mask & (counts < support.sum())),
                              ("edge_out",~mask & (counts > 0)),("outside",counts == 0)):
            size = N**3 if label == "box" else int(select.sum())
            if label in labels:
                assert size == labels[label]["cells"]
            if not size:
                continue
            row = compare(*(f[select] for f in fields))
            if label in labels:
                np.testing.assert_allclose(row["zoom_rms"], labels[label]["difference_rms"],
                                           atol=0, rtol=1e-10)
            assert np.isfinite(list(row.values())).all()
            rows.append(dict(mass_msun=mass,region=label,centres=size,**row))
        del fields
    with open("scales.csv","x") as f:
        writer = csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__ == "__main__":
    with set_workers(2):
        run()
