"""Validate a one-fluid DMO parent HDF5 checkpoint before restarting it."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np


def validate(snapshot, expected_ranks=32):
    n=512**3
    with h5py.File(snapshot,'r') as f:
        h=f['header'].attrs
        attr=lambda name: np.asarray(h[name]).item()
        a=float(attr('aexp')); step=int(attr('nstep_coarse'))
        assert 0<a<=1.00000001 and step>0
        assert int(attr('ncpu'))==expected_ranks and int(attr('levelmin'))==9 and int(attr('nlevelmax'))==11
        np.testing.assert_allclose([float(attr('omega_m')),float(attr('omega_b'))],
                                   [.3149999976158142,.04930169880390167],rtol=1.e-10,atol=0)
        assert 'particles' in f and 'hydro' not in f
        p=f['particles']; ids=p['identity']
        assert ids.dtype.kind in 'iu' and ids.shape==(n,)
        # Validate exact membership in bounded chunks. Counts only, no
        # alteration to the original particle order or checkpoint fields.
        visited=np.zeros(n,dtype=np.bool_)
        for start in range(0,n,2**20):
            sl=slice(start,min(start+2**20,n))
            idx=np.asarray(ids[sl],dtype=np.int64)-1
            assert min(idx)>=0 and max(idx)<n
            if np.unique(idx).size!=len(idx) or np.any(visited[idx]):
                raise ValueError('Duplicate parent identity')
            visited[idx]=True
            mass=p['mass'][sl]
            assert np.all(mass==1/n)
            for i in range(1,4):
                x=p[f'x_{i}'][sl]; v=p[f'v_{i}'][sl]
                assert np.isfinite(x).all() and np.all((x>=0)&(x<1)) and np.isfinite(v).all()
        assert np.all(visited)
        return dict(aexp=a,redshift=1/a-1,coarse_step=step,particles=n,bytes=snapshot.stat().st_size,
                    output_counter=int(attr('ifout')),schedule_counter=int(attr('iout')),
                    omega_m=float(attr('omega_m')),omega_b=float(attr('omega_b')),
                    ncpu=int(attr('ncpu')),levelmin=int(attr('levelmin')),levelmax=int(attr('nlevelmax')))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('snapshot',type=Path)
    parser.add_argument('--ranks',type=int,choices=(24,32),default=32)
    args=parser.parse_args()
    print(json.dumps(validate(args.snapshot,args.ranks),indent=2,allow_nan=False))
