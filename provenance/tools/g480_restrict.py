"""Compare nested GRAFIC velocities at identical L8 support and separation."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from lcdm_g434_trace_density import grid,traced

ref = Path('provenance/results')
cs = json.loads((ref/'g480_mach_1763595/units.json').read_text())['sound_kms']


def rms(x):
    return np.sqrt(np.mean(x*x))


def links(cells):
    index = {tuple(cell):j for j,cell in enumerate(cells)}
    pairs = [(j,index[tuple((x+e)%256)],i) for j,x in enumerate(cells)
             for i,e in enumerate(np.eye(3,dtype=int)) if tuple((x+e)%256) in index]
    assert pairs and len(set(pairs))==len(pairs)
    return np.array(pairs).T


def fields(folder,level,cells):
    path = folder/'ics'/f'level_{level:03d}'
    mask,origin = grid(path/'ic_refmap',99,level)
    def sample(name):
        x,o = grid(path/name,99,level)
        np.testing.assert_array_equal(o,origin)
        assert x.shape==mask.shape
        y = traced(mask,x,o,cells,2**(level-8))
        assert np.isfinite(y).all()
        return y
    rho = 1+sample('ic_deltab')
    assert rho.min()>.1
    density = rho.mean(axis=1)
    volume, mass, var = [],[],[]
    for axis in 'xyz':
        v = sample('ic_velb'+axis)
        u = (rho*v).mean(axis=1)/density
        volume.append(v.mean(axis=1))
        mass.append(u)
        var.append((rho*(v-u[:,None])**2).mean(axis=1)/density)
        np.testing.assert_allclose(var[-1]+u*u,(rho*v*v).mean(axis=1)/density,rtol=2e-12,atol=1e-12)
    return density,np.array(volume).T,np.array(mass).T,np.sum(var,axis=0)


def run(low,high=None):
    previous = None
    rows = []
    for root,depth in [(low,11)]+([(high,12)] if high else []):
        info = json.loads((root/'audit.json').read_text())
        pos = np.loadtxt(root/'points.txt')
        cells = (np.floor(256*pos).astype(int)+info['shift_xyz'])%256
        assert cells.shape==(2930,3)
        if previous is None:
            previous = cells
        np.testing.assert_array_equal(cells,previous)
        j,k,axis = links(cells)
        def jump(v):
            return (v[k,axis]-v[j,axis])/cs
        for level in range(8,depth+1):
            d,vol,vel,var = fields(root,level,cells)
            if depth==11 and level==8:
                d0,v0 = d,vel
            for label,v in [('volume',vol),('mass',vel)]:
                diff = jump(v)
                rows.append([depth,level,label,len(cells),len(j),np.max(abs(d-d0)),
                    np.sqrt(np.mean(np.sum((v-v0)**2,axis=1))),rms(diff),rms(diff-jump(v0)),
                    np.mean(diff < -1),np.mean(diff > 1),np.sqrt(np.average(var,weights=d)),
                    .5*(5/3)*(2/3)*np.average(var,weights=d)/cs**2])
    with open('matched.csv','w') as stream:
        writer = csv.writer(stream,lineterminator='\n')
        writer.writerow('ic_max level weighting parents pairs max_density_delta rms_vector_delta_kms jump_rms_mach rms_jump_delta_mach compression_fraction expansion_fraction internal_dispersion_kms internal_kinetic_over_thermal'.split())
        writer.writerows(rows)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
