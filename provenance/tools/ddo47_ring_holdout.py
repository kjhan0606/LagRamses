"""Test transfer of a velocity-shape discriminator to a disjoint noise corner."""
from pathlib import Path
import sys
import csv
import numpy as np


def evaluate(source):
    for beam in ("R","NA"):
        with np.load(source/f"{beam}.npz") as z:
            corners=z["corner"]
            curves=np.stack([z[law] for law in ("core","qumond")])
            clean=np.stack([z[law+"_clean"] for law in ("core","qumond")])
        delta=clean[1]-clean[0]
        for held in range(4):
            other=[c for c in range(4) if c!=held]
            # Estimate covariance on halo injections alone, including shifts in
            # noise means between training corners. No paired noise subtraction.
            train=curves[0,corners!=held]
            cov=np.cov(train.T)
            L=np.linalg.cholesky(.9*cov+.1*np.diag(cov.diagonal()))
            for free_offset in (False,True):
                d=np.linalg.solve(L,delta)
                c=np.linalg.solve(L,np.ones(len(delta)))
                if free_offset:
                    d-=c*(c@d)/(c@c)
                weights=np.linalg.solve(L.T,d)/np.linalg.norm(d)
                if free_offset:
                    np.testing.assert_allclose(weights.sum(),0,atol=1e-12)
                score=(curves-clean[0])@weights
                # Require <=5% exceedance in *each* training corner. Equality
                # stays with the halo. No held-out spectra enter this cutoff.
                cut=max(np.quantile(score[0,corners==i],.95,method="higher") for i in other)
                assert all((score[0,corners==i]>cut).mean()<=.05 for i in other)
                flag=score[:,corners==held]>cut
                yield dict(beam=beam,free_offset=int(free_offset),held=held,n=flag.shape[1],
                           halo_flag=int(flag[0].sum()),qumond_flag=int(flag[1].sum()),
                           threshold=cut,clean_separation=delta@weights)


with open("holdout.csv","x") as f:
    rows=list(evaluate(Path(sys.argv[1])))
    writer=csv.DictWriter(f,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
