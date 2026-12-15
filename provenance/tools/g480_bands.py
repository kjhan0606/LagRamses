"""Orthogonal decomposition of resolution changes on the initial mass lattice."""
import sys
from pathlib import Path
import numpy as np
from g480_scale import restrict
from g480_force import read
from rar_dwarf_rank import write


def bands(x):
    # Equal masses at both resolutions after restriction to common L10 blocks.
    x = x-x.mean((0,1))
    coarse = x.mean(1,keepdims=True)
    mid = restrict(x,9).reshape(-1,2,2,2,3)
    for axis in (1,2,3):
        mid = mid.repeat(2,axis)
    mid = mid.reshape(x.shape)
    parts = np.stack([np.broadcast_to(coarse,x.shape),mid-coarse,x-mid])
    gram = parts.reshape(3,-1) @ parts.reshape(3,-1).T
    p = (x*x).sum()
    np.testing.assert_allclose(gram,np.diag(np.diag(gram)),atol=p*1e-12)
    np.testing.assert_allclose(np.trace(gram),p,rtol=1e-12)
    return parts


def check():
    z,y,x = np.indices((4,4,4))
    expected = np.zeros((3,2,64,3))
    expected[0,0,:,0] = -1
    expected[0,1,:,0] = 1
    expected[1,:,:,1] = (2*(y//2)-1).ravel()
    expected[2,:,:,2] = (2*(x%2)-1).ravel()
    np.testing.assert_allclose(bands(expected.sum(0)+[3,4,5]),expected)


def main(labels,low,high):
    a,b = read(low,11),read(high,12)
    with np.load(labels) as f:
        v,i = f['virial_votes'],f['inner_votes']
    rows = []
    for region,take in dict(virial_all=v==5,inner_any=i>0,virial_any=v>0,full=v>=0).items():
        g = bands(a[take,:,3:6])
        dg = bands(b[take,:,3:6]-a[take,:,3:6])
        du = bands(b[take,:,7:]-a[take,:,7:])
        total = np.linalg.norm(dg)
        for label,x,d,u in zip(('L8','L9-L8','L10-L9'),g,dg,du):
            dot = (d*u).sum()
            corr = dot/(np.linalg.norm(d)*np.linalg.norm(u))
            rem = np.linalg.norm(d-dot/(u*u).sum()*u)/np.linalg.norm(d)
            np.testing.assert_allclose(rem**2+corr**2,1,atol=1e-12,rtol=0)
            y = x+d
            rows.append(dict(region=region,band=label,parents=take.sum(),
                change_power_fraction=(np.linalg.norm(d)/total)**2,
                relative_rms=np.linalg.norm(d)/np.linalg.norm(x),
                force_alignment=(x*y).sum()/(np.linalg.norm(x)*np.linalg.norm(y)),
                amplitude_ratio=np.linalg.norm(y)/np.linalg.norm(x),
                delta_alignment=corr,delta_orthogonal_fraction=rem,
                combined_relative_rms=total/np.linalg.norm(g)))
    write(Path('bands.csv'),rows)


if __name__=='__main__':
    check()
    if sys.argv[1:]!=['--test']:
        main(*map(Path,sys.argv[1:]))
