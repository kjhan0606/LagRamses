"""Sufficient local support at z=0 for an ideal spherical grid floor."""
from pathlib import Path
import numpy as np
from g480_cic import BOX, R, RAYS, BITS
from lvhis_na import read
from rar_dwarf_rank import write

def count(r,c):
    # Count integer cell centres strictly within r parent spacings.
    x = np.arange(-int(np.ceil(r))-2,int(np.ceil(r))+3)+.5
    q = r*r-(x[:,None]-c[0])**2-(x[None,:]-c[1])**2
    z = np.sqrt(np.maximum(q,0))
    lo = np.floor(c[2]-z-.5)+1
    hi = np.ceil(c[2]+z-.5)-1
    return int(np.maximum(hi-lo+1,0).sum())

def main():
    src = Path('provenance/results/ngc1744_parent_1758264/products/counts.csv')
    offsets = [float(r['offset_kpc']) for r in read(src) if r['group']=='480']
    assert len(offsets)==5 and min(offsets)==0
    rng = np.random.default_rng(480)
    for r in (1.5,3.,6.5):
        x = np.indices((21,21,21)).reshape(3,-1).T-10+.5
        for c in [np.zeros(3),np.full(3,.5),rng.random(3)]:
            assert count(r,c)==(np.linalg.norm(x-c,axis=1)<r).sum()
    rows = []
    for level in (17,18):
        dx = BOX/2**level
        for drift in (0,max(offsets)):
            for halo in (0,1,2):
                # CIC sites differ by at most dx along each axis, their parent
                # centres differ by another dx/2. Include halo extra child layers.
                bound = R[-1]+drift+np.sqrt(3)*(1.5+halo)*dx
                radius = (np.floor(10*bound)+1)/10
                size = radius/(2*dx)
                samples = []
                shifts = np.indices((2*halo+1,)*3).reshape(3,-1).T-halo
                for c in rng.random((16,3)):
                    offset = rng.normal(size=3)
                    offset *= drift/np.linalg.norm(offset)
                    rays = (RAYS.reshape(-1,3)+offset)/dx+2*c
                    child = np.floor(rays[:,None,:]-.5).astype(int)+BITS
                    parents = (child[:,:,None,:]+shifts)//2
                    assert np.max(np.linalg.norm(parents+.5-c,axis=-1))<size
                    samples.append(count(size,c))
                rows.append(dict(level=level,cell_kpc=dx,offset_kpc=drift,layers=halo,
                                 sufficient_kpc=bound,rounded_radius_kpc=radius,
                                 diameter_box=2*radius/BOX,oct_min=min(samples),oct_max=max(samples)))
                print(level,drift,halo,round(radius,1),min(samples),max(samples))
    write(Path('geometry.csv'),rows)

if __name__=='__main__':
    main()
