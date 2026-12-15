"""Realization-specific sensitivity of the z=49 signed GR baryon spectra.

Without arguments, remeasure all ratios from radial.npz. With a GPFS root,
also make the radial sufficient statistics from the common MUSIC white field.
No synthetic gas fields are evolved.
"""
import csv
import json
from pathlib import Path
import sys

import numpy as np

L = 25.
N = 256
EDGES = (0., .5, 1., 2., 4., 8., 16., 32., 56.)
VARIANTS = ('archive', 'dense51', 'dense102', 'coarse', 'fine', 'coarse_fixed',
            'coarse_fixed_tighter', 'coarse_2', 'coarse_fixed_2', 'coarse_4', 'coarse_fixed_4')


def prepare(base):
    from qumond_parent_spectra import lattice, spline
    from qumond_noise_replay import noise
    archive = base/'initial_conditions/qumond_lcdm_grafic_z49_n256_1260246'
    src = base/'analysis'
    mask, wave, k, mult = lattice(N, L)
    white = noise(archive/'work_qumond/wnoise_0008.bin', mask, N)
    r2 = np.rint((k*(L/(2*np.pi)))**2).astype(int)
    np.testing.assert_allclose(k, np.sqrt(r2)*(2*np.pi/L), rtol=1e-14)
    counts = np.bincount(r2, weights=mult)
    j = np.flatnonzero(counts)
    p = np.bincount(r2, weights=mult*abs(white)**2)[j]
    np.testing.assert_allclose(p.sum(), mult@(abs(white)**2), rtol=1e-12)
    data = dict(radius2=j, modes=counts[j].astype(int), noise_weight=p)
    k = np.sqrt(j)*(2*np.pi/L)
    for label, file in [
        ('lcdm', archive/'lcdm_control_transfer_out_z49.dat'),
        ('archive', archive/'qumond_baryon_transfer_out_z49.dat'),
        ('dense51', src/'q_camb_full_l10_k51200_1271319/dense_transfer.dat'),
        ('dense102', src/'q_camb_full_l10_k102400_1272226/dense_transfer.dat')]:
        table = np.loadtxt(file, usecols=(0,2,11))
        if label in ('archive','lcdm'):
            assert len(table) == (199 if label=='archive' else 222)
        data[label] = np.stack([spline(table, col, k) for col in (1,2)])
    for label in VARIANTS[3:]:
        d = src/('parent_resume_1758827' if label.endswith(('_2','_4')) else 'q_camb_thermo_1757359')/label
        cfg = json.loads((d/'settings.json').read_text())
        assert cfg['transfer_fields']==['delta_baryon','v_newtonian_baryon']
        assert cfg['omega_cdm']==0 and cfg['omega_b']==.0493017 and cfg['h']==.6736
        with np.load(d/'samples.npz') as a:
            assert a['redshift']==49
            table = np.column_stack([a['q_Mpc_inv']/.6736, a['transfer']])
        data[label] = np.stack([spline(table, col, k) for col in (1,2)])
    np.savez_compressed('radial.npz', **data)


def stats(x, y, w):
    a, b, c = w@(x*x), w@(y*y), w@(x*y)
    assert min(a,b)>0 and np.isfinite([a,b,c]).all()
    return dict(ratio=np.sqrt(a/b), r=c/np.sqrt(a*b),
                shift=np.sqrt((w@((x-y)**2))/b), opposite_power=(w@((x*y<0)*y*y))/b)


def report():
    norm = json.loads(Path('normalization.json').read_text())
    prior = json.loads(Path('spectra.json').read_text())
    assert norm['reference']==prior['reference']
    vr = norm['qumond_baryon_only_gr']['target_vfact_km_s_per_Mpc_h']/norm['lcdm']['target_vfact_km_s_per_Mpc_h']
    with np.load('radial.npz') as f:
        a = dict(f)
    j = a['radius2']
    k = (2*np.pi/L)*np.sqrt(j)
    w = a['noise_weight']*k**norm['reference']['n_s']
    assert a['modes'].sum()==(N-1)**3-1 and np.all(w>0)
    assert np.all(np.diff(j)>0) and j[0]==1 and j[-1]==3*(N//2-1)**2
    for name in ('lcdm', *VARIANTS):
        assert a[name].shape==(2,len(j)) and np.isfinite(a[name]).all()
    entries, shifts,checks = [], [], []
    bands = [(str(i+1),(k>=l)&(k<h)) for i,(l,h) in enumerate(zip(EDGES,EDGES[1:]))]
    bands += [('j1to7',j<=49), ('j1to3',j<=9), ('j4to5',(j>9)&(j<=25)), ('j6to7',(j>25)&(j<=49))]
    for band,t in bands:
        n = int(a['modes'][t].sum())
        if band=='j1to7':
            assert n==1418
        if band.isdigit():
            orig=prior['bands'][int(band)-1]
            assert orig['modes']==n and orig['k_h_Mpc']==list(EDGES[int(band)-1:int(band)+1])
            observed=orig['spectra']
        for label in VARIANTS:
            row = dict(band=band, n=n, variant=label)
            for field,col,weight,scale,pkey in [('delta',0,w,1.,'P_delta'), ('C',1,w,1.,'P_theta'),
                                                ('v',1,w/k**2,vr,'P_velocity_longitudinal')]:
                result=stats(a[label][col,t]*scale,a['lcdm'][col,t],weight[t])
                row['R_'+field]=result['ratio']
                row['r_'+field]=result['r']
                if band.isdigit() and label=='archive':
                    ratio=np.sqrt(observed['qumond'][pkey]/observed['lcdm'][pkey])
                    r=observed['qumond_vs_lcdm']['density']['correlation']
                    checks.append(dict(band=band,field=field,archived_ratio=ratio,replay_ratio=result['ratio'],
                                       relative_ratio_error=result['ratio']/ratio-1,
                                       delta_r_density=row['r_delta']-r))
            entries.append(row)
        for label,ref in [('archive','dense102'), ('dense51','dense102'), ('coarse_fixed','fine'),
                          ('coarse_fixed_2','coarse_fixed_4'), ('coarse_fixed','coarse_fixed_tighter'),
                          ('fine','dense102')]:
            for field,col,weight in [('delta',0,w),('C',1,w),('v',1,w/k**2)]:
                shifts.append(dict(band=band,variant=label,reference=ref,field=field,
                              **stats(a[label][col,t],a[ref][col,t],weight[t])))
    for stem,rows in [('correlations',entries),('shifts',shifts),('replay',checks)]:
        with open(stem+'.csv','x') as f:
            writer = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    assert len(checks)==24
    for c in checks:
        if int(c['band'])<=3:
            assert abs(c['relative_ratio_error'])<1.e-5 and abs(c['delta_r_density'])<1.e-5
    np.testing.assert_allclose(list(stats(np.array([2.,-2]),np.array([-1.,1]),np.array([1.,3.])).values()),
                               [2,-1,3,1],rtol=1e-15)
    print('Signed replay complete. All 8 counts and long-wave archive checks passed.')


if __name__=='__main__':
    if len(sys.argv)==2:
        prepare(Path(sys.argv[1]))
    report()
