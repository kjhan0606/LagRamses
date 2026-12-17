"""Compare expanded L13 baryon transfer support with the validated L12 seed."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import CubicSpline

from qumond_camb_thermo_probe import H, lattice_shells


def transfer(directory):
    with np.load(directory/'samples.npz',allow_pickle=False) as f:
        if float(f['redshift'].item())!=99.:
            raise ValueError('Wrong transfer epoch')
        k = f['q_Mpc_inv'].astype(float)/H
        fields = f['transfer'].astype(float)
    if not np.isfinite(fields).all() or min(k)<=0 or np.any(np.diff(k)<=0):
        raise ValueError('Invalid signed transfer')
    return k,[CubicSpline(np.log(k),values,bc_type='natural',extrapolate=False) for values in fields.T]


def main(old,new):
    previous, reference = transfer(old)
    current, extended = transfer(new)
    n=8192
    k,count=lattice_shells(n,25/n)
    if current[0]>k[0] or current[-1]<k[-1] or previous[0]>k[0]:
        raise ValueError('Incomplete Fourier support')
    cutoff = min(previous[-1],np.sqrt(3)*np.pi*4096/25)
    bands = [0.,16.,32.,64.,128.,256.,445.75933175420136,cutoff,k[-1]]
    if np.any(np.diff(bands)<=0):
        raise ValueError('Unexpected L12 overlap or L13 extension')
    label_fields=(('density',0,.965),('peculiar_speed',1,.965-2),('Newtonian_force',0,.965-2))
    totals={name:np.zeros((len(bands)-1,3)) for name,_,_ in label_fields}
    for start in range(0,len(k),1000000):
        kk=k[start:start+1000000]
        multiplicities=count[start:start+1000000]
        x=np.log(kk)
        values=np.column_stack([s(x) for s in extended])
        band=np.minimum(np.searchsorted(bands,kk,side='right')-1,len(bands)-2)
        for name,col,power in label_fields:
            w=multiplicities*kk**power
            v=values[:,col]
            retained=kk<cutoff
            before=np.zeros_like(v)
            before[retained]=reference[col](x[retained])
            term=totals[name]
            term[:,0]+=np.bincount(band,weights=w*v*v,minlength=len(bands)-1)
            term[:,1]+=np.bincount(band,weights=w*before*before,minlength=len(bands)-1)
            term[:,2]+=np.bincount(band,weights=w*(v-before)**2,minlength=len(bands)-1)
    report=dict(level=13,mesh=n,box_Mpc_h=25.,z=99.,k_h_Mpc=[float(k[0]),float(k[-1])],
                old_cutoff_h_Mpc=float(cutoff),new_table_max_h_Mpc=float(current[-1]),fields={})
    for name,table in totals.items():
        total=float(table[:,0].sum())
        if not np.isfinite(table).all() or total<=0:
            raise ValueError('Invalid weighted transfer comparison')
        report['fields'][name]=dict(relative_rms_old_truncated_vs_new=float(np.sqrt(table[:,2].sum()/total)),
                                    extended_variance_fraction=float(table[-1,0]/total),
                                    overlap_relative_rms=float(np.sqrt(table[:-1,2].sum()/table[:-1,0].sum())),
                                    bands=[dict(k_h_Mpc=[float(lo),float(hi)],new_variance_fraction=float(row[0]/total),
                                                old_truncated_error_variance_fraction=float(row[2]/total))
                                           for (lo,hi),row in zip(zip(bands,bands[1:]),table,strict=True)])
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
