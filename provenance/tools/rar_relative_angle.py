"""Rotate only H I at fixed ring-mean Newtonian force in two mapped dwarfs."""
import csv
from pathlib import Path
import sys
import numpy as np
from ddo168_field import (samples, plane, fits, WCS, SkyCoord, match, volume, R,
                          KPC_CM, A0_CGS, UNITS_TIME_S, discrete_reference,
                          sample, M_PER_KPC, write_table)
from ddo133_field import R as R133

root = Path(__file__).resolve().parents[1]/'results'


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def sources(src, light, cells):
    d = read(root/'ddo133_field_1753130/0/products/curves.csv')
    mesh = 'base' if cells==256 else 'fine'
    with np.load(root/'ddo133_maps_1753106/products/p3_0.npz') as z:
        for name in ('natural','robust'):
            subset = [row for row in d if row['frame']=='raw' and row['mesh']==mesh
                      and row['light']=='cut' and row['gas']==name]
            ref = np.array([[float(row[k]) for row in subset] for k in
                            ('radius_kpc','newton_mean_ms2','qumond_mean_ms2','nfw_mean_ms2')])
            np.testing.assert_allclose(ref[0],R133)
            yield 'DDO133',name,R133,z['cut'],z[name],ref[1:]
    folder = 'ddo168_field_1755705' if cells==256 else 'ddo168_refine_1755712'
    d = read(root/folder/'products/curves.csv')
    row, = [a for a in read(light) if a['method']=='all']
    origin = SkyCoord(float(row['ra']),float(row['dec']),unit='deg')
    image,h = fits.getdata(src/'UGC08320_irac1.fits',header=True)
    stars,_ = plane(samples(image,WCS(h).celestial,origin,130,True),46.5)
    for name,tag in [('natural','NA'),('robust','R')]:
        w,hi = match(src/f'DDO168_{tag}_X0_P_R.FITS',13.5)
        gas,_ = plane(samples(hi,w,origin,240),46.5)
        subset = [row for row in d if int(row['cells'])==cells and row['map']==tag
                  and float(row['inc'])==46.5 and int(row['box'])==32]
        ref = np.array([[float(row[k]) for row in subset] for k in
                        ('r_kpc','bar_ms2','qumond_ms2','nfw_ms2')])
        np.testing.assert_allclose(ref[0],R)
        yield 'DDO168',name,R,stars,gas,ref[1:]


def fields(stars,gas,r,cells):
    density = volume(stars,gas,32,cells)
    length = 32*KPC_CM
    g,q = discrete_reference(density,1/cells,A0_CGS*UNITS_TIME_S**2/length)
    return np.array([sample(field,r,dict(unit_length_cm=length))[0][0].mean(axis=1)
                     for field in (g,q)])


def shells(grid):
    x = 2*np.arange(len(grid))+1-len(grid)
    return np.bincount((x[:,None]**2+x[None,:]**2).ravel(),weights=grid.ravel())


if __name__ == "__main__":
    src,light,out = map(Path,sys.argv[1:4])
    cells = int(sys.argv[4])
    assert cells in (256,512)
    out.mkdir()
    rows,summary = [],[]
    for galaxy,name,r,stars,gas,ref in sources(src, light, cells):
        use = r>=1.
        assert np.all(ref[:,use]>0)
        for ns,ng in ([(0,1),(0,2),(0,3),(1,1)] if cells==256 else [(0,1)]):
            print(galaxy,name,ns,ng,flush=True)
            rotated = np.rot90(gas,ng)
            assert np.abs(shells(rotated)-shells(gas)).sum() < 1.e-12*gas.sum()
            g,q = fields(np.rot90(stars,ns),rotated,r,cells)
            h = ref[2]+(g-ref[0])
            np.testing.assert_allclose(g,ref[0],rtol=2e-10,atol=1e-24)
            np.testing.assert_allclose(h,ref[2],rtol=2e-10,atol=1e-24)
            if ns==ng:
                np.testing.assert_allclose(q,ref[1],rtol=2e-10,atol=1e-24)
            assert (q[use]>0).all()
            delta = np.log10(q[use]/ref[1,use])
            speed = np.sqrt(r[use]*M_PER_KPC)/1e3*(np.sqrt(q[use])-np.sqrt(ref[1,use]))
            key = dict(galaxy=galaxy,gas=name,stars_turns=ns,gas_turns=ng,cells=cells)
            for j,d,v in zip(np.where(use)[0],delta,speed):
                rows.append(dict(**key,r=r[j],g0=ref[0,j],g=g[j],q0=ref[1,j],q=q[j],
                                 nfw0=ref[2,j],nfw=h[j],delta_dex=d,dv_kms=v))
            summary.append(dict(**key,rings=int(sum(use)),newton_max_rel=max(abs(g[use]/ref[0,use]-1)),
                                q_rms_dex=np.sqrt(np.mean(delta**2)),q_peak_dex=max(abs(delta)),
                                peak_kms=max(abs(speed)),peak_radius=r[use][abs(speed).argmax()]))
    assert len(summary)==(16 if cells==256 else 4)
    write_table(out/'rings.csv',rows)
    write_table(out/'summary.csv',summary)
